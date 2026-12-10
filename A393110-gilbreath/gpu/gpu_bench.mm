// gpu_bench.mm - CPU vs GPU (Metal) speed test for the difference-triangle step.
//
// Both sides get exactly the same input: the prime gaps of ~1e9 consecutive
// primes near 10^16, cut into independent slices. Every slice's depth from the
// GPU is checked against the CPU, and two slices against brute force.
//
// Build:  ./build.sh        Run:  ./gpu_bench   (options: --at 1e16 --slices 8192 --slice 131072)
#import <Foundation/Foundation.h>
#import <Metal/Metal.h>

#include <primesieve.hpp>

#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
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
  int64_t S;
  int64_t base;
  int32_t K;
  int32_t pad;
};

int main(int argc, char** argv) {
  @autoreleasepool {
    double at = 1e16;
    i64 NS = 8192;    // slices
    i64 S = 131072;   // columns (primes) per slice
    const int K = 1280;
    for (int i = 1; i + 1 < argc; i += 2) {
      std::string a = argv[i];
      if (a == "--at") at = atof(argv[i + 1]);
      else if (a == "--slices") NS = atoll(argv[i + 1]);
      else if (a == "--slice") S = atoll(argv[i + 1]);
    }
    const unsigned T = std::max(1u, std::thread::hardware_concurrency());
    const uint64_t X = (uint64_t)at;
    const i64 need = NS * S + K;  // primes needed
    printf("Test: %lld slices x %lld primes near %.0e (%.2e primes), K=%d, %u CPU threads\n", (long long)NS,
           (long long)S, at, (double)need, K, T);

    // ---------------- 1. generate primes in parallel, keep only gaps
    double t0 = now();
    const double width = (double)need * std::log(at) * 1.06 + 1e8;
    const uint64_t part = (uint64_t)(width / T) + 1;
    std::vector<std::vector<u16>> pg(T);
    std::vector<uint64_t> firstp(T), lastp(T);
    std::vector<std::thread> th;
    for (unsigned t = 0; t < T; t++)
      th.emplace_back([&, t]() {
        uint64_t lo = X + t * part, hi = lo + part;
        primesieve::iterator it;
        it.jump_to(lo, hi);
        uint64_t p = it.next_prime(), prev = p;
        firstp[t] = p;
        pg[t].reserve((size_t)(part / std::log(at) * 1.1));
        while (true) {
          p = it.next_prime();
          if (p >= hi) break;
          pg[t].push_back((u16)(p - prev));
          prev = p;
        }
        lastp[t] = prev;
      });
    for (auto& x : th) x.join();
    th.clear();
    std::vector<u16> gaps;
    gaps.reserve(need);
    for (unsigned t = 0; t < T; t++) {
      if (t > 0) gaps.push_back((u16)(firstp[t] - lastp[t - 1]));
      gaps.insert(gaps.end(), pg[t].begin(), pg[t].end());
      std::vector<u16>().swap(pg[t]);
    }
    double tgen = now() - t0;
    if ((i64)gaps.size() < need - 1) {
      fprintf(stderr, "not enough primes generated (%zu < %lld)\n", gaps.size(), (long long)need - 1);
      return 1;
    }
    gaps.resize(need - 1);
    const double numbers = (double)need * std::log(at);  // approx. span of numbers covered
    printf("Prime generation (CPU, %u threads): %.2f s  -> %.2e numbers/s\n", T, tgen,
           (double)(lastp[T - 1] - X) / tgen);

    // ---------------- 2. CPU triangle
    std::vector<int> cpuFull(NS), gpuFull(NS, -1);
    double tcpu = 1e9;
    for (int rep = 0; rep < 2; rep++) {
      std::atomic<i64> next{0};
      t0 = now();
      for (unsigned t = 0; t < T; t++)
        th.emplace_back([&]() {
          SliceCPU c(K, 8192);
          for (;;) {
            i64 s = next++;
            if (s >= NS) return;
            cpuFull[s] = c.run(gaps.data() + s * S, S);
          }
        });
      for (auto& x : th) x.join();
      th.clear();
      tcpu = std::min(tcpu, now() - t0);
    }
    printf("CPU triangle (%u threads):        %.3f s  -> %.2e primes/s = %.2e numbers/s\n", T, tcpu,
           need / tcpu, numbers / tcpu);

    // brute-force spot check of two slices
    for (i64 s : {(i64)0, NS / 2}) {
      int br = brute(gaps.data() + s * S, S, K);
      printf("  brute-force check slice %lld: brute=%d cpu=%d %s\n", (long long)s, br, cpuFull[s],
             br == cpuFull[s] ? "ok" : "MISMATCH");
    }

    // ---------------- 3. GPU
    id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
    if (!dev) { fprintf(stderr, "No Metal device\n"); return 1; }
    printf("GPU: %s (kernel v2)\n", [[dev name] UTF8String]);
    std::string here = argv[0];
    here = here.substr(0, here.find_last_of('/') + 1);
    std::ifstream f(here + "tri.metal");
    if (!f) f.open("tri.metal");
    if (!f) { fprintf(stderr, "cannot find tri.metal next to the program\n"); return 1; }
    std::stringstream ss;
    ss << f.rdbuf();
    const std::string kernelSrc = ss.str();

    id<MTLBuffer> gbuf = [dev newBufferWithLength:gaps.size() * sizeof(u16) + 64 options:MTLResourceStorageModeShared];
    memcpy([gbuf contents], gaps.data(), gaps.size() * sizeof(u16));
    id<MTLBuffer> obuf = [dev newBufferWithLength:NS * sizeof(int) options:MTLResourceStorageModeShared];
    id<MTLCommandQueue> q = [dev newCommandQueue];

    struct Cfg { int blk, tg; };
    double best = 1e9;
    Cfg bestc{0, 0};
    for (Cfg c : {Cfg{2048, 256}, Cfg{2048, 512}, Cfg{4096, 256}, Cfg{4096, 512}, Cfg{4096, 1024}}) {
      char defs[128];
      snprintf(defs, sizeof defs, "#define KMAX %d\n#define BLK %d\n#define TG %d\n", K, c.blk, c.tg);
      NSString* src = [NSString stringWithUTF8String:(std::string(defs) + kernelSrc).c_str()];
      NSError* err = nil;
      MTLCompileOptions* opt = [MTLCompileOptions new];
      id<MTLLibrary> lib = [dev newLibraryWithSource:src options:opt error:&err];
      if (!lib) { printf("  BLK=%d TG=%d: shader compile failed:\n%s\n", c.blk, c.tg, [[err localizedDescription] UTF8String]); continue; }
      id<MTLFunction> fn = [lib newFunctionWithName:@"tri"];
      id<MTLComputePipelineState> pso = [dev newComputePipelineStateWithFunction:fn error:&err];
      if (!pso) { printf("  BLK=%d TG=%d: pipeline failed: %s\n", c.blk, c.tg, [[err localizedDescription] UTF8String]); continue; }
      if ((int)[pso maxTotalThreadsPerThreadgroup] < c.tg) {
        printf("  BLK=%d TG=%d: skipped (max %lu threads per group)\n", c.blk, c.tg,
               (unsigned long)[pso maxTotalThreadsPerThreadgroup]);
        continue;
      }
      double tg = 1e9;
      bool failed = false;
      for (int rep = 0; rep < 2 && !failed; rep++) {
        memset([obuf contents], 0xff, NS * sizeof(int));
        const i64 batch = 256;
        std::vector<id<MTLCommandBuffer>> cbs;
        t0 = now();
        for (i64 base = 0; base < NS; base += batch) {
          i64 n = std::min(batch, NS - base);
          id<MTLCommandBuffer> cb = [q commandBuffer];
          id<MTLComputeCommandEncoder> enc = [cb computeCommandEncoder];
          [enc setComputePipelineState:pso];
          [enc setBuffer:gbuf offset:0 atIndex:0];
          [enc setBuffer:obuf offset:0 atIndex:1];
          Params p{S, base, K, 0};
          [enc setBytes:&p length:sizeof(p) atIndex:2];
          [enc dispatchThreadgroups:MTLSizeMake((NSUInteger)n, 1, 1) threadsPerThreadgroup:MTLSizeMake(c.tg, 1, 1)];
          [enc endEncoding];
          [cb commit];
          cbs.push_back(cb);
        }
        for (auto cb : cbs) {
          [cb waitUntilCompleted];
          if ([cb status] == MTLCommandBufferStatusError) {
            fprintf(stderr, "  GPU error: %s\n", [[[cb error] localizedDescription] UTF8String]);
            failed = true;
          }
        }
        tg = std::min(tg, now() - t0);
      }
      if (failed) continue;
      memcpy(gpuFull.data(), [obuf contents], NS * sizeof(int));
      i64 bad = 0, firstBad = -1;
      for (i64 s = 0; s < NS; s++)
        if (gpuFull[s] != cpuFull[s]) { bad++; if (firstBad < 0) firstBad = s; }
      printf("  BLK=%d TG=%-4d: %.3f s -> %.2e primes/s = %.2e numbers/s | %.2fx CPU | %s", c.blk, c.tg, tg,
             need / tg, numbers / tg, tcpu / tg, bad ? "MISMATCHES" : "all slices match CPU");
      if (bad) printf(" (%lld bad, first slice %lld: gpu %d vs cpu %d)", (long long)bad, (long long)firstBad,
                      gpuFull[firstBad], cpuFull[firstBad]);
      printf("\n");
      if (!bad && tg < best) { best = tg; bestc = c; }
    }

    printf("\nSummary (numbers/s, higher is better):\n");
    printf("  prime generation, CPU : %.2e\n", (double)(lastp[T - 1] - X) / tgen);
    printf("  triangle, CPU         : %.2e\n", numbers / tcpu);
    if (bestc.blk)
      printf("  triangle, GPU (best)  : %.2e   (BLK=%d TG=%d, %.2fx the CPU triangle)\n", numbers / best, bestc.blk,
             bestc.tg, tcpu / best);
    else
      printf("  triangle, GPU         : no valid result\n");
  }
  return 0;
}
