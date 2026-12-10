// gpu_bench2.mm - barrier-free GPU kernel (tri_sg.metal) + a real CPU+GPU pipeline test.
//
// Part 1: kernel settings sweep on ~2.7e8 primes near 10^16 (each result checked against the CPU).
// Part 2: the same stretch of numbers processed two ways, end to end (finding primes included):
//   A) CPU only: every thread finds the primes of a batch, then does its triangle;
//   B) CPU + GPU: same, but when a GPU slot is free the thread hands its batch's triangle
//      to the GPU and moves on to find the primes of the next batch.
//   Per-batch depths from A and B must be identical.
//
// Build: bash build2.sh     Run: ./gpu_bench2   [--at 1e16] [--range 4e11] [--batch 1e9] [--slots 6]
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <primesieve.hpp>

#include <atomic>
#include <chrono>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include "tri_cpu.hpp"
using namespace tri;

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

struct Params {
  int32_t K, nslices, pad0, pad1;
};

static std::string g_src;

static id<MTLComputePipelineState> make_pso(id<MTLDevice> dev, int K, int E, int SGN, std::string& err) {
  char defs[160];
  snprintf(defs, sizeof defs, "#define KMAX %d\n#define E %d\n#define SGN %d\n", K, E, SGN);
  NSString* src = [NSString stringWithUTF8String:(std::string(defs) + g_src).c_str()];
  NSError* e = nil;
  id<MTLLibrary> lib = [dev newLibraryWithSource:src options:[MTLCompileOptions new] error:&e];
  if (!lib) { err = std::string("compile: ") + [[e localizedDescription] UTF8String]; return nil; }
  id<MTLFunction> fn = [lib newFunctionWithName:@"tri_sg"];
  id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:fn error:&e];
  if (!pso) { err = std::string("pipeline: ") + [[e localizedDescription] UTF8String]; return nil; }
  if ((int)[pso maxTotalThreadsPerThreadgroup] < 32 * SGN) { err = "too many threads per group"; return nil; }
  return pso;
}

// primes in [lo, hi) plus K more after hi; writes gaps to out; returns b = #primes in [lo, hi)
static i64 gen_batch(uint64_t lo, uint64_t hi, int K, u16* out, i64 cap, i64& ngaps) {
  primesieve::iterator it;
  it.jump_to(lo, hi + (uint64_t)K * 4000);
  uint64_t prev = it.next_prime();
  i64 count = 1, n = 0, b = prev >= hi ? 0 : -1;
  for (;;) {
    if (b >= 0 && count >= b + K) break;
    uint64_t p = it.next_prime();
    if (b < 0 && p >= hi) b = count;
    if (n >= cap) return -1;
    out[n++] = (u16)(p - prev);
    prev = p;
    count++;
  }
  ngaps = n;
  return b;
}

static int cpu_batch(SliceCPU& c, const u16* g, i64 b, i64 S) {
  int full = 0;
  for (i64 off = 0; off < b; off += S) full = std::max(full, c.run(g + off, std::min(S, b - off)));
  return full;
}

int main(int argc, char** argv) {
  @autoreleasepool {
    double at = 1e16, range = 4e11, batchW = 1e9;
    int slots = 6;
    const int K = 1280;
    for (int i = 1; i + 1 < argc; i += 2) {
      std::string a = argv[i];
      if (a == "--at") at = atof(argv[i + 1]);
      else if (a == "--range") range = atof(argv[i + 1]);
      else if (a == "--batch") batchW = atof(argv[i + 1]);
      else if (a == "--slots") slots = atoi(argv[i + 1]);
    }
    const unsigned T = std::max(1u, std::thread::hardware_concurrency());
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    if (!dev) { fprintf(stderr, "No Metal device\n"); return 1; }
    {
      std::string here = argv[0];
      here = here.substr(0, here.find_last_of('/') + 1);
      std::ifstream f(here + "tri_sg.metal");
      if (!f) f.open("tri_sg.metal");
      if (!f) { fprintf(stderr, "cannot find tri_sg.metal\n"); return 1; }
      std::stringstream ss;
      ss << f.rdbuf();
      g_src = ss.str();
    }
    id<MTLCommandQueue> q = [dev newCommandQueue];
    printf("GPU: %s (kernel v3, barrier-free) | %u CPU threads\n\n", [[dev name] UTF8String], T);

    // ================= Part 1: kernel sweep =================
    const uint64_t X0 = (uint64_t)at;
    const i64 cap0 = (i64)(1e10 / std::log(at) * 1.2) + 4 * K;
    std::vector<u16> g0(cap0);
    i64 ng0 = 0;
    i64 b0 = gen_batch(X0, X0 + 10000000000ULL, K, g0.data(), cap0, ng0);
    printf("Part 1: kernel settings on %.2e primes near %.0e\n", (double)b0, at);

    struct Best { double rate = 0; int E = 0, SGN = 0; i64 S = 0; } best;
    double cpuRate1 = 0;
    for (i64 S : {(i64)32768, (i64)131072}) {
      const i64 ns = (b0 + S - 1) / S;
      std::vector<int> cpuR(ns), gpuR(ns);
      std::atomic<i64> nx{0};
      double t0 = now();
      std::vector<std::thread> th;
      for (unsigned t = 0; t < T; t++)
        th.emplace_back([&]() {
          SliceCPU c(K, 8192);
          for (;;) {
            i64 s = nx++;
            if (s >= ns) return;
            cpuR[s] = c.run(g0.data() + s * S, std::min(S, b0 - s * S));
          }
        });
      for (auto& x : th) x.join();
      double tc = now() - t0;
      double numbers = 1e10;
      cpuRate1 = std::max(cpuRate1, numbers / tc);
      printf("  slice %6lld | CPU triangle: %.2e numbers/s\n", (long long)S, numbers / tc);

      id<MTLBuffer> gb = [dev newBufferWithBytes:g0.data() length:ng0 * sizeof(u16) + 64 options:MTLResourceStorageModeShared];
      id<MTLBuffer> ob = [dev newBufferWithLength:ns * sizeof(int64_t) options:MTLResourceStorageModeShared];
      id<MTLBuffer> lb = [dev newBufferWithLength:ns * sizeof(int32_t) options:MTLResourceStorageModeShared];
      id<MTLBuffer> rb = [dev newBufferWithLength:ns * sizeof(int32_t) options:MTLResourceStorageModeShared];
      for (i64 s = 0; s < ns; s++) {
        ((int64_t*)[ob contents])[s] = s * S;
        ((int32_t*)[lb contents])[s] = (int32_t)std::min(S, b0 - s * S);
      }
      for (int E : {48, 64}) {
        for (int SGN : {1, 2, 3}) {
          std::string err;
          id<MTLComputePipelineState> pso = make_pso(dev, K, E, SGN, err);
          if (!pso) { printf("  slice %6lld E=%d SGN=%d: %s\n", (long long)S, E, SGN, err.c_str()); continue; }
          double tg = 1e9;
          bool failed = false;
          for (int rep = 0; rep < 2; rep++) {
            memset([rb contents], 0xff, ns * sizeof(int32_t));
            t0 = now();
            id<MTLCommandBuffer> cb = [q commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
            [enc setComputePipelineState:pso];
            [enc setBuffer:gb offset:0 atIndex:0];
            [enc setBuffer:ob offset:0 atIndex:1];
            [enc setBuffer:lb offset:0 atIndex:2];
            [enc setBuffer:rb offset:0 atIndex:3];
            Params p{K, (int32_t)ns, 0, 0};
            [enc setBytes:&p length:sizeof(p) atIndex:4];
            [enc dispatchThreadgroups:MTLSizeMake((ns + SGN - 1) / SGN, 1, 1) threadsPerThreadgroup:MTLSizeMake(32 * SGN, 1, 1)];
            [enc endEncoding];
            [cb commit];
            [cb waitUntilCompleted];
            if ([cb status] == MTLCommandBufferStatusError) {
              printf("  slice %6lld E=%d SGN=%d: GPU error %s\n", (long long)S, E, SGN, [[[cb error] localizedDescription] UTF8String]);
              failed = true;
              break;
            }
            tg = std::min(tg, now() - t0);
          }
          if (failed) continue;
          memcpy(gpuR.data(), [rb contents], ns * sizeof(int32_t));
          i64 bad = 0;
          for (i64 s = 0; s < ns; s++) bad += gpuR[s] != cpuR[s];
          double r = numbers / tg;
          printf("  slice %6lld E=%d SGN=%d: GPU %.2e numbers/s = %.2fx CPU | %s\n", (long long)S, E, SGN, r, r / (numbers / tc),
                 bad ? "MISMATCH" : "all slices match CPU");
          if (!bad && r > best.rate) best = {r, E, SGN, S};
        }
      }
    }
    if (best.E == 0) { printf("\nNo GPU setting produced correct results; stopping.\n"); return 1; }
    printf("  best GPU setting: slice %lld, E=%d, SGN=%d -> %.2e numbers/s (%.2fx the CPU triangle)\n\n",
           (long long)best.S, best.E, best.SGN, best.rate, best.rate / cpuRate1);
    std::vector<u16>().swap(g0);

    // ================= Part 2: CPU-only vs CPU+GPU pipeline =================
    std::string err;
    id<MTLComputePipelineState> pso = make_pso(dev, K, best.E, best.SGN, err);
    const i64 S = best.S;
    const uint64_t XA = (uint64_t)at + 20000000000ULL;
    const i64 nb = (i64)(range / batchW);
    const uint64_t W = (uint64_t)batchW;
    const i64 cap = (i64)(batchW / std::log(at) * 1.3) + 4 * K;
    const i64 maxSlices = cap / S + 2;
    printf("Part 2: %lld batches of %.0e numbers from %.4e, finding primes included\n", (long long)nb, batchW, (double)XA);

    // ---- A: CPU only
    std::vector<int> resA(nb, -1), resB(nb, -1);
    double tA;
    {
      std::atomic<i64> nx{0};
      double t0 = now();
      std::vector<std::thread> th;
      for (unsigned t = 0; t < T; t++)
        th.emplace_back([&]() {
          std::vector<u16> buf(cap);
          SliceCPU c(K, 8192);
          for (;;) {
            i64 i = nx++;
            if (i >= nb) return;
            i64 ng;
            i64 b = gen_batch(XA + i * W, XA + (i + 1) * W, K, buf.data(), cap, ng);
            resA[i] = cpu_batch(c, buf.data(), b, S);
          }
        });
      for (auto& x : th) x.join();
      tA = now() - t0;
      printf("  A) CPU only     : %6.2f s -> %.2e numbers/s\n", tA, range / tA);
    }

    // ---- B: CPU + GPU
    {
      struct Slot {
        id<MTLBuffer> g, offs, lens, out;
        bool busy = false;
      };
      std::vector<Slot> sl(slots);
      for (auto& s : sl) {
        s.g = [dev newBufferWithLength:cap * sizeof(u16) + 64 options:MTLResourceStorageModeShared];
        s.offs = [dev newBufferWithLength:maxSlices * sizeof(int64_t) options:MTLResourceStorageModeShared];
        s.lens = [dev newBufferWithLength:maxSlices * sizeof(int32_t) options:MTLResourceStorageModeShared];
        s.out = [dev newBufferWithLength:maxSlices * sizeof(int32_t) options:MTLResourceStorageModeShared];
      }
      std::mutex mu;
      std::condition_variable cv;
      int inflight = 0;
      std::atomic<i64> gpuBatches{0};
      std::atomic<bool> gpuError{false};
      int* resBp = resB.data();
      Slot* slp = sl.data();
      std::atomic<i64> nx{0};
      double t0 = now();
      std::vector<std::thread> th;
      for (unsigned t = 0; t < T; t++)
        th.emplace_back([&]() {
          std::vector<u16> buf(cap);
          SliceCPU c(K, 8192);
          for (;;) {
            i64 i = nx++;
            if (i >= nb) return;
            int si = -1;
            {
              std::lock_guard<std::mutex> lk(mu);
              for (int k = 0; k < slots; k++)
                if (!sl[k].busy) { sl[k].busy = true; si = k; inflight++; break; }
            }
            i64 ng;
            if (si < 0) {  // no free GPU slot: do it on the CPU
              i64 b = gen_batch(XA + i * W, XA + (i + 1) * W, K, buf.data(), cap, ng);
              resB[i] = cpu_batch(c, buf.data(), b, S);
              continue;
            }
            Slot& s = sl[si];
            i64 b = gen_batch(XA + i * W, XA + (i + 1) * W, K, (u16*)[s.g contents], cap, ng);
            const i64 ns = (b + S - 1) / S;
            for (i64 k = 0; k < ns; k++) {
              ((int64_t*)[s.offs contents])[k] = k * S;
              ((int32_t*)[s.lens contents])[k] = (int32_t)std::min(S, b - k * S);
            }
            id<MTLCommandBuffer> cb = [q commandBuffer];
            id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
            [enc setComputePipelineState:pso];
            [enc setBuffer:s.g offset:0 atIndex:0];
            [enc setBuffer:s.offs offset:0 atIndex:1];
            [enc setBuffer:s.lens offset:0 atIndex:2];
            [enc setBuffer:s.out offset:0 atIndex:3];
            Params p{K, (int32_t)ns, 0, 0};
            [enc setBytes:&p length:sizeof(p) atIndex:4];
            [enc dispatchThreadgroups:MTLSizeMake((ns + best.SGN - 1) / best.SGN, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(32 * best.SGN, 1, 1)];
            [enc endEncoding];
            const i64 bi = i;
            const int sidx = si;
            std::mutex* mup = &mu;
            std::condition_variable* cvp = &cv;
            int* infp = &inflight;
            std::atomic<i64>* gbp = &gpuBatches;
            std::atomic<bool>* gep = &gpuError;
            [cb addCompletedHandler:^(id<MTLCommandBuffer> done) {
              if ([done status] == MTLCommandBufferStatusError) gep->store(true);
              const int32_t* o = (const int32_t*)[slp[sidx].out contents];
              int full = 0;
              for (i64 k = 0; k < ns; k++) full = std::max(full, (int)o[k]);
              resBp[bi] = full;
              (*gbp)++;
              std::lock_guard<std::mutex> lk(*mup);
              slp[sidx].busy = false;
              (*infp)--;
              cvp->notify_all();
            }];
            [cb commit];
          }
        });
      for (auto& x : th) x.join();
      {
        std::unique_lock<std::mutex> lk(mu);
        cv.wait(lk, [&] { return inflight == 0; });
      }
      double tB = now() - t0;
      i64 diff = 0;
      for (i64 i = 0; i < nb; i++) diff += resA[i] != resB[i];
      printf("  B) CPU + GPU    : %6.2f s -> %.2e numbers/s | GPU took %lld of %lld batches | %s%s\n", tB, range / tB,
             (long long)gpuBatches.load(), (long long)nb, diff ? "RESULTS DIFFER" : "results identical to A",
             gpuError.load() ? " | GPU ERROR" : "");
      printf("\nSpeed-up from adding the GPU: %.2fx\n", tA / tB);
    }
  }
  return 0;
}
