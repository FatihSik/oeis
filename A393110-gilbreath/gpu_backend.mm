// gpu_backend.mm - Metal implementation of gpu_backend.hpp (used by: make gpu).
// Kernel: tri_sg.metal (one 32-thread SIMD group per slice, no threadgroup barriers),
// with the settings that won the benchmark on an M5 Pro: E = 48, 2 SIMD groups per threadgroup.
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <mach-o/dyld.h>

#include <algorithm>
#include <fstream>
#include <mutex>
#include <sstream>
#include <vector>

#include "gpu_backend.hpp"

namespace gpu {
namespace {
struct KParams {
  int32_t K, nslices, pad0, pad1;
};
struct Slot {
  id<MTLBuffer> g, offs, lens, out;
  bool busy = false;
};
const int E = 48, SGN = 2;
id<MTLDevice> g_dev;
id<MTLCommandQueue> g_q;
id<MTLComputePipelineState> g_pso;
std::vector<Slot> g_slots;
std::mutex g_mu;
int g_K = 0;
int64_t g_cols = 0, g_S = 0, g_maxSlices = 0;

std::string read_kernel() {
  std::string dir;
  char path[4096];
  uint32_t size = sizeof path;
  if (_NSGetExecutablePath(path, &size) == 0) {
    std::string p(path);
    dir = p.substr(0, p.find_last_of('/') + 1);
  }
  for (const std::string& f : {dir + "tri_sg.metal", std::string("tri_sg.metal"), dir + "gpu/tri_sg.metal"}) {
    std::ifstream in(f);
    if (in) {
      std::stringstream ss;
      ss << in.rdbuf();
      return ss.str();
    }
  }
  return "";
}
}  // namespace

bool init(int K, int slots, int64_t slotCols, int64_t sliceCols, std::string& info) {
  @autoreleasepool {
    g_dev = MTLCreateSystemDefaultDevice();
    if (!g_dev) { info = "no Metal device"; return false; }
    std::string src = read_kernel();
    if (src.empty()) { info = "tri_sg.metal not found next to the program"; return false; }
    char defs[160];
    snprintf(defs, sizeof defs, "#define KMAX %d\n#define E %d\n#define SGN %d\n", K, E, SGN);
    NSString* s = [NSString stringWithUTF8String:(std::string(defs) + src).c_str()];
    NSError* err = nil;
    id<MTLLibrary> lib = [g_dev newLibraryWithSource:s options:[MTLCompileOptions new] error:&err];
    if (!lib) { info = std::string("shader compile failed: ") + [[err localizedDescription] UTF8String]; return false; }
    id<MTLFunction> fn = [lib newFunctionWithName:@"tri_sg"];
    g_pso = [g_dev newComputePipelineStateWithFunction:fn error:&err];
    if (!g_pso) { info = std::string("pipeline failed: ") + [[err localizedDescription] UTF8String]; return false; }
    if ((int)[g_pso maxTotalThreadsPerThreadgroup] < 32 * SGN) { info = "GPU allows too few threads per group"; return false; }
    g_q = [g_dev newCommandQueue];
    g_K = K;
    g_cols = slotCols;
    g_S = sliceCols;
    g_maxSlices = slotCols / sliceCols + 2;
    g_slots.resize(slots);
    for (auto& sl : g_slots) {
      sl.g = [g_dev newBufferWithLength:(slotCols + K + 8) * sizeof(uint16_t) options:MTLResourceStorageModeShared];
      sl.offs = [g_dev newBufferWithLength:g_maxSlices * sizeof(int64_t) options:MTLResourceStorageModeShared];
      sl.lens = [g_dev newBufferWithLength:g_maxSlices * sizeof(int32_t) options:MTLResourceStorageModeShared];
      sl.out = [g_dev newBufferWithLength:g_maxSlices * sizeof(int32_t) options:MTLResourceStorageModeShared];
      if (!sl.g || !sl.offs || !sl.lens || !sl.out) { info = "could not allocate GPU buffers"; return false; }
    }
    info = [[g_dev name] UTF8String];
    return true;
  }
}

int try_acquire() {
  std::lock_guard<std::mutex> lk(g_mu);
  for (size_t i = 0; i < g_slots.size(); i++)
    if (!g_slots[i].busy) {
      g_slots[i].busy = true;
      return (int)i;
    }
  return -1;
}

uint16_t* gaps(int slot) { return (uint16_t*)[g_slots[slot].g contents]; }

void release(int slot) {
  std::lock_guard<std::mutex> lk(g_mu);
  g_slots[slot].busy = false;
}

void submit(int slot, int64_t ncols, std::function<void(int, bool)> done) {
  @autoreleasepool {
    Slot& sl = g_slots[slot];
    const int64_t ns = (ncols + g_S - 1) / g_S;
    int64_t* offs = (int64_t*)[sl.offs contents];
    int32_t* lens = (int32_t*)[sl.lens contents];
    for (int64_t k = 0; k < ns; k++) {
      offs[k] = k * g_S;
      lens[k] = (int32_t)std::min(g_S, ncols - k * g_S);
    }
    id<MTLCommandBuffer> cb = [g_q commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
    [enc setComputePipelineState:g_pso];
    [enc setBuffer:sl.g offset:0 atIndex:0];
    [enc setBuffer:sl.offs offset:0 atIndex:1];
    [enc setBuffer:sl.lens offset:0 atIndex:2];
    [enc setBuffer:sl.out offset:0 atIndex:3];
    KParams p{g_K, (int32_t)ns, 0, 0};
    [enc setBytes:&p length:sizeof(p) atIndex:4];
    [enc dispatchThreadgroups:MTLSizeMake((NSUInteger)((ns + SGN - 1) / SGN), 1, 1)
        threadsPerThreadgroup:MTLSizeMake(32 * SGN, 1, 1)];
    [enc endEncoding];
    id<MTLBuffer> outb = sl.out;
    [cb addCompletedHandler:^(id<MTLCommandBuffer> b) {
      const bool ok = [b status] == MTLCommandBufferStatusCompleted;
      const int32_t* o = (const int32_t*)[outb contents];
      int f = 0;
      for (int64_t k = 0; k < ns; k++) f = std::max(f, (int)o[k]);
      done(f, ok);
      release(slot);
    }];
    [cb commit];
  }
}
}  // namespace gpu
