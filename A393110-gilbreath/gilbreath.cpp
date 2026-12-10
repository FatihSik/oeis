// gilbreath.cpp - resumable verifier for the Proth-Gilbreath conjecture
//
// Rows: d_0(n) = p_n (p_1 = 2), d_k(n) = |d_{k-1}(n) - d_{k-1}(n+1)|.
// Conjecture: d_k(1) = 1 for every k >= 1.
//
// Odlyzko's reduction: every entry d_k(j) with j >= 2 is even. If some row G
// starts with 1 and every other entry is 0 or 2, then every later row also
// starts with 1. So for the first N primes it is enough to find the deepest
// row M in which some entry d_k(j), j >= 2, exceeds 2 (and check d_k(1) = 1
// up to that depth). The "depth" is then G = M + 1 (OEIS A393110).
//
// The range [0, target) is split into fixed-width chunks. A chunk [s, e)
// needs only its own primes plus K "halo" primes after e, so chunks are
// independent: run them in any order, stop at any time, and resume later.
// Each finished chunk is one line in an append-only log file.
//
// Build:  make            (needs primesieve: brew install primesieve)
// Usage:  ./gilbreath help

#include <primesieve.hpp>

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <functional>
#include <memory>
#include <cerrno>
#include <chrono>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <deque>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include <fcntl.h>
#include <sys/file.h>
#include <sys/ioctl.h>
#include <sys/stat.h>
#include <unistd.h>

#include "tri_cpu.hpp"
#ifdef GILBREATH_GPU
#include "gpu_backend.hpp"
#endif

using u64 = uint64_t;
using i64 = int64_t;
using u16 = uint16_t;

static const char* VERSION = "1.4";
static const i64 NEG_INF = INT64_MIN / 4;
static const i64 POS_INF = INT64_MAX / 4;

// ---------------------------------------------------------------- stop flag
// g_drain: start no new chunks, let the ones in progress finish (no work lost)
// g_stop:  abandon chunks in progress right away (finished chunks stay saved)
static std::atomic<bool> g_drain{false};
static std::atomic<bool> g_stop{false};
static std::atomic<int> g_signals{0};

static void say(const char* msg) {
  ssize_t r = write(2, msg, strlen(msg));
  (void)r;
}

static void on_signal(int sig) {
  if (sig == SIGHUP) {  // terminal closed
    g_drain = true;
    g_stop = true;
    return;
  }
  int n = ++g_signals;
  if (n == 1) {
    g_drain = true;
    say("\r\033[K\nStopping: finishing the chunks in progress so no work is lost (at most a couple of "
        "minutes).\nPress Ctrl-C again to stop immediately instead.\n");
  } else if (n == 2) {
    g_drain = true;
    g_stop = true;
    say("\r\033[KStopping now. Chunks in progress are dropped; every finished chunk is already saved.\n");
  } else {
    _exit(130);
  }
}

// ---------------------------------------------------------------- numbers
// Accepts 123, 1e16, 1.5e15, 10^16, 2^40.
static bool parse_u64(const char* s, u64& out) {
  std::string t(s);
  t.erase(std::remove(t.begin(), t.end(), '_'), t.end());
  t.erase(std::remove(t.begin(), t.end(), ','), t.end());
  size_t caret = t.find('^');
  if (caret != std::string::npos) {
    char* end;
    unsigned long long base = strtoull(t.substr(0, caret).c_str(), &end, 10);
    if (*end) return false;
    unsigned long long ex = strtoull(t.substr(caret + 1).c_str(), &end, 10);
    if (*end) return false;
    unsigned __int128 v = 1;
    for (unsigned long long i = 0; i < ex; i++) {
      v *= base;
      if (v > (unsigned __int128)UINT64_MAX) return false;
    }
    out = (u64)v;
    return true;
  }
  size_t epos = t.find_first_of("eE");
  std::string mant = t.substr(0, epos);
  long ex = 0;
  if (epos != std::string::npos) {
    char* end;
    ex = strtol(t.c_str() + epos + 1, &end, 10);
    if (*end) return false;
  }
  size_t dot = mant.find('.');
  std::string digits = mant;
  if (dot != std::string::npos) {
    digits = mant.substr(0, dot) + mant.substr(dot + 1);
    ex -= (long)(mant.size() - dot - 1);
  }
  if (digits.empty()) return false;
  for (char c : digits)
    if (c < '0' || c > '9') return false;
  unsigned __int128 v = 0;
  for (char c : digits) {
    v = v * 10 + (c - '0');
    if (v > (unsigned __int128)UINT64_MAX) return false;
  }
  for (; ex > 0; ex--) {
    v *= 10;
    if (v > (unsigned __int128)UINT64_MAX) return false;
  }
  for (; ex < 0; ex++) {
    if (v % 10) return false;
    v /= 10;
  }
  out = (u64)v;
  return true;
}

static std::string sci(u64 x) {
  if (x == 0) return "0";
  int e = 0;
  u64 m = x;
  while (m % 10 == 0) { m /= 10; e++; }
  char buf[64];
  if (m == 1) { snprintf(buf, sizeof buf, "1e%d", e); return buf; }
  if (m < 10000 && e > 3) {
    std::string ms = std::to_string(m);
    int e2 = e + (int)ms.size() - 1;
    std::string r = ms.substr(0, 1);
    if (ms.size() > 1) r += "." + ms.substr(1);
    snprintf(buf, sizeof buf, "%se%d", r.c_str(), e2);
    return buf;
  }
  return std::to_string(x);
}

static std::string commas(u64 x) {
  std::string s = std::to_string(x), r;
  int n = 0;
  for (int i = (int)s.size() - 1; i >= 0; i--) {
    r += s[i];
    if (++n % 3 == 0 && i > 0) r += ',';
  }
  std::reverse(r.begin(), r.end());
  return r;
}

static std::string hms(double secs) {
  long s = (long)(secs + 0.5);
  char buf[64];
  if (s >= 3600)
    snprintf(buf, sizeof buf, "%ldh %02ldm", s / 3600, (s / 60) % 60);
  else if (s >= 60)
    snprintf(buf, sizeof buf, "%ldm %02lds", s / 60, s % 60);
  else
    snprintf(buf, sizeof buf, "%lds", s);
  return buf;
}

static std::string now_iso() {
  time_t t = time(nullptr);
  struct tm lt;
  localtime_r(&t, &lt);
  char buf[32];
  strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%S", &lt);
  return buf;
}

static double wall() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// ---------------------------------------------------------------- the core
struct Params {
  int K = 1280;      // rows tracked (must exceed the true depth)
  int B = 8192;      // primes per block (must be >= K + 1)
  bool skip = true;  // skip provably-quiet deep rows (exact; off = slow check)
  // --gpu mode
  bool gpu = false;
  int gpuSlots = 6;
  i64 gpuBatch = (i64)1 << 25;    // columns (primes) per batch handed to GPU or CPU
  i64 gpuSlice = 131072;          // columns per slice inside a batch
  u64 gpuEdge = 200000000ULL;     // head/tail of each chunk always done by the CPU path
};

struct ChunkResult {
  u64 primes = 0;  // number of primes in [s, e)
  int full = 0;    // deepest row with an entry > 2 in this chunk's columns
  int trunc = 0;   // same, counting only entries built from primes < e
  int col1 = -1;   // chunk 0 only: 1 = d_k(1) == 1 for all k <= K, 0 = FAIL
  bool cap = false;      // full >= K: rerun with a larger --cap
  bool aborted = false;  // stopped before finishing (not logged)
  u64 first = 0, last = 0;  // first and last prime in [s, e)
};

static inline u16 ad(u16 a, u16 b) { return a > b ? (u16)(a - b) : (u16)(b - a); }

// next row from v (length L) with carry = value just before v[0]; returns max
static inline u16 step_row(const u16* __restrict v, u16 carry, u16* __restrict nx, int L) {
  nx[0] = ad(carry, v[0]);
  u16 mx = nx[0];
  for (int i = 1; i < L; i++) {
    u16 d = ad(v[i - 1], v[i]);
    nx[i] = d;
    mx = d > mx ? d : mx;
  }
  return mx;
}

static inline u16 gaps_row(const u64* __restrict p, u64 carry, u16* __restrict nx, int L) {
  nx[0] = (u16)(p[0] - carry);
  u16 mx = nx[0];
  for (int i = 1; i < L; i++) {
    u16 d = (u16)(p[i] - p[i - 1]);
    nx[i] = d;
    mx = d > mx ? d : mx;
  }
  return mx;
}

// index of the last entry > 2, or -1
static inline int last_big(const u16* v, int L) {
  int i = L;
  while (i > 0) {
    int lo = i >= 64 ? i - 64 : 0;
    u16 mx = 0;
    for (int t = lo; t < i; t++) mx = v[t] > mx ? v[t] : mx;
    if (mx > 2) {
      for (int t = i - 1; t >= lo; t--)
        if (v[t] > 2) return t;
    }
    i = lo;
  }
  return -1;
}

class ChunkRunner {
 public:
  explicit ChunkRunner(const Params& P) : P_(P) {
    cur_.resize(P.B);
    nxt_.resize(P.B);
    a_.resize(P.B);
    b_.resize(P.B);
    tri_.resize(P.K + 2);
    carry_.resize(P.K + 1);
    lastbad_.resize(P.K + 1);
  }

  ChunkResult run(u64 s, u64 e, const std::atomic<bool>* stop) {
    const int K = P_.K;
    R_ = ChunkResult();
    chunk0_ = (s <= 2);
    gen_ = 0;
    bidx_ = -1;
    e_ = e;
    last_in_ = 0;
    std::fill(lastbad_.begin(), lastbad_.end(), NEG_INF);

    it_.jump_to(s, e + (u64)K * 4000 + 100000000ULL);

    int n0 = fill(cur_.data());
    if (bidx_ == 0) {  // no primes in [s, e)
      R_.primes = 0;
      return R_;
    }
    R_.first = cur_[0];
    int n1 = fill(nxt_.data());
    if (n0 < K + 1) {  // cannot happen when B >= K + 1 and the chunk has a prime
      fprintf(stderr, "internal error: block too short\n");
      exit(2);
    }

    // initial triangle on the first K + 1 primes (columns 0 .. K - k in row k)
    for (int i = 0; i < K; i++) tri_[i] = (u16)(cur_[i + 1] - cur_[i]);
    carry0_ = cur_[K];
    int len = K;
    for (int k = 1; k <= K; k++) {
      if (k > 1) {
        for (int i = 0; i + 1 < len; i++) tri_[i] = ad(tri_[i], tri_[i + 1]);
        len--;
      }
      if (chunk0_ && tri_[0] != 1) R_.col1 = 0;
      for (int i = 0; i < len; i++)
        if (tri_[i] > 2) rec(k, i);
      carry_[k] = tri_[len - 1];
    }
    if (chunk0_ && R_.col1 != 0) R_.col1 = 1;

    i64 P = K + 1;
    process(cur_.data() + (K + 1), n0 - (K + 1), P);
    P += n0 - (K + 1);
    for (;;) {
      if (stop && stop->load(std::memory_order_relaxed)) {
        R_.aborted = true;
        return R_;
      }
      std::swap(cur_, nxt_);
      int L = n1;
      if (L == 0) break;
      n1 = fill(nxt_.data());
      process(cur_.data(), L, P);
      P += L;
    }
    R_.primes = (u64)bidx_;
    R_.last = last_in_;
    R_.cap = R_.full >= K;
    return R_;
  }

 private:
  // generate up to B primes: all primes >= s, up to K primes past e
  int fill(u64* buf) {
    const int K = P_.K, B = P_.B;
    int n = 0;
    while (n < B) {
      if (bidx_ >= 0 && gen_ >= bidx_ + K) break;
      u64 p = it_.next_prime();
      if (bidx_ < 0) {
        if (p >= e_) bidx_ = gen_;
        else last_in_ = p;
      }
      buf[n++] = p;
      gen_++;
    }
    return n;
  }

  i64 bknown() const { return bidx_ < 0 ? POS_INF : bidx_; }

  // an entry > 2 at row k, local column j
  inline void rec(int k, i64 j) {
    if (j > lastbad_[k]) lastbad_[k] = j;
    if (chunk0_ && j == 0) return;  // global column 1 is checked separately
    i64 b = bknown();
    if (j >= b) return;  // belongs to the next chunk
    if (k > R_.full) R_.full = k;
    if (j + k <= b - 1 && k > R_.trunc) R_.trunc = k;
  }

  void found_big(int k, const u16* v, int L, i64 c0) {
    const int K = P_.K;
    i64 b = bknown();
    bool body = (c0 + L - 1 <= b - 1 - K) && !(chunk0_ && c0 <= 0);
    if (body) {
      if (k > R_.full) R_.full = k;
      if (k > R_.trunc) R_.trunc = k;
      int t = last_big(v, L);
      if (t >= 0 && c0 + t > lastbad_[k]) lastbad_[k] = c0 + t;
    } else {
      for (int i = 0; i < L; i++)
        if (v[i] > 2) rec(k, c0 + i);
    }
  }

  // append L new primes (local indices P .. P + L - 1) to the triangle
  void process(const u64* p, int L, i64 P) {
    if (L <= 0) return;
    const int K = P_.K;
    u16* out = a_.data();
    u16* tmp = b_.data();
    u16 mx = gaps_row(p, carry0_, out, L);
    carry0_ = p[L - 1];
    int k = 1;
    for (;;) {
      i64 c0 = P - k;  // column of out[0]
      if (mx > 2) found_big(k, out, L, c0);
      bool quiet = P_.skip && L >= K + 1 && k < K && lastbad_[k] < P - K;
      if (k == K || quiet) {
        carry_[k] = out[L - 1];
        if (quiet) {
          // rows k+1..K over these columns contain only 0s and 2s;
          // only their last values (the carries) are needed.
          int m = K - k;
          u16* t = tri_.data();
          for (int i = 0; i <= m; i++) t[i] = out[L - 1 - m + i];
          for (int s = 1; s <= m; s++) {
            for (int i = 0; i + s <= m; i++) t[i] = ad(t[i], t[i + 1]);
            carry_[k + s] = t[m - s];
          }
        }
        return;
      }
      u16 c = carry_[k];
      carry_[k] = out[L - 1];
      mx = step_row(out, c, tmp, L);
      std::swap(out, tmp);
      k++;
    }
  }

  Params P_;
  primesieve::iterator it_;
  std::vector<u64> cur_, nxt_;
  std::vector<u16> a_, b_, tri_, carry_;
  std::vector<i64> lastbad_;
  u64 carry0_ = 0;
  i64 gen_ = 0, bidx_ = -1;
  u64 e_ = 0, last_in_ = 0;
  bool chunk0_ = false;
  ChunkResult R_;
};


// ---------------------------------------------------------------- --gpu mode
// A chunk [s, e) is split into
//   head [s, s+H)     : ChunkRunner (CPU) - includes the first-column check for chunk 0
//   body [s+H, e-H)   : primes streamed once, cut into batches of gpuBatch columns; each batch
//                       goes to the GPU if a slot is free, otherwise its slices run on the CPU
//   tail [e-H, e)     : ChunkRunner (CPU) - gives the truncated depth at e
// Every column of the chunk belongs to exactly one part, and each part sees the true
// triangle (its K halo primes are simply the following primes), so
//   full  = max(head.full, body, tail.full)
//   trunc = max(head.full, body, tail.trunc)   (tail has far more than K primes)
#ifdef GILBREATH_GPU
class HybridRunner {
 public:
  explicit HybridRunner(const Params& P)
      : P_(P), cpu_(P), slice_(P.K, P.B), priv_(P.gpuBatch + P.K + 8), tmp_(P.K + 8) {}

  ChunkResult run(u64 s, u64 e, const std::atomic<bool>* stop) {
    const u64 H = P_.gpuEdge;
    if (e - s < 4 * H) return cpu_.run(s, e, stop);
    ChunkResult A = cpu_.run(s, s + H, stop);
    if (A.aborted) return A;
    i64 bodyPrimes = 0;
    int bodyFull = 0;
    bool gpuErr = false;
    if (!body(s + H, e - H, bodyPrimes, bodyFull, gpuErr, stop)) {
      ChunkResult R;
      R.aborted = true;
      return R;
    }
    if (gpuErr) {
      fprintf(stderr, "\nGPU error while processing [%llu, %llu); chunk not saved.\n", (unsigned long long)s,
              (unsigned long long)e);
      g_drain = true;
      ChunkResult R;
      R.aborted = true;
      return R;
    }
    ChunkResult C = cpu_.run(e - H, e, stop);
    if (C.aborted) return C;
    ChunkResult R;
    R.primes = A.primes + (u64)bodyPrimes + C.primes;
    R.full = std::max(std::max(A.full, bodyFull), C.full);
    R.trunc = std::max(std::max(A.full, bodyFull), C.trunc);
    R.col1 = A.col1;
    R.cap = R.full >= P_.K;
    R.first = A.first;
    R.last = C.last;
    gpuBatches = gpuB_;
    cpuBatches = cpuB_;
    return R;
  }

  u64 gpuBatches = 0, cpuBatches = 0;  // cumulative, for statistics

 private:
  struct Ctx {
    std::mutex m;
    std::condition_variable cv;
    int pending = 0;
    int full = 0;
    bool err = false;
  };

  void dispatch(Ctx& ctx, int slot, u16* buf, i64 n) {
    if (slot < 0) {
      int f = 0;
      for (i64 off = 0; off < n; off += P_.gpuSlice) f = std::max(f, slice_.run(buf + off, std::min(P_.gpuSlice, n - off)));
      std::lock_guard<std::mutex> lk(ctx.m);
      ctx.full = std::max(ctx.full, f);
      cpuB_++;
      return;
    }
    {
      std::lock_guard<std::mutex> lk(ctx.m);
      ctx.pending++;
    }
    gpuB_++;
    Ctx* c = &ctx;
    gpu::submit(slot, n, [c](int f, bool ok) {
      std::lock_guard<std::mutex> lk(c->m);
      c->full = std::max(c->full, f);
      if (!ok) c->err = true;
      c->pending--;
      c->cv.notify_all();
    });
  }

  static void wait_all(Ctx& ctx) {
    std::unique_lock<std::mutex> lk(ctx.m);
    ctx.cv.wait(lk, [&] { return ctx.pending == 0; });
  }

  // primes in [lo, hi): returns false if stopped
  bool body(u64 lo, u64 hi, i64& bodyPrimes, int& bodyFull, bool& gpuErr, const std::atomic<bool>* stop) {
    const int K = P_.K;
    const i64 NB = P_.gpuBatch;
    Ctx ctx;
    primesieve::iterator it;
    it.jump_to(lo, hi + (u64)K * 4000 + 100000000ULL);
    u64 prev = it.next_prime();
    i64 count = 1;              // primes generated so far
    i64 bb = prev >= hi ? 0 : -1;  // primes in [lo, hi), once known
    i64 base = 0;               // first column of the current batch
    int slot = gpu::try_acquire();
    u16* buf = slot >= 0 ? gpu::gaps(slot) : priv_.data();
    i64 pos = 0;                // gaps in buf
    for (;;) {
      if (bb >= 0 && bb - base <= 0) {  // nothing left for this batch
        if (slot >= 0) gpu::release(slot);
        break;
      }
      const i64 need = (bb >= 0 ? std::min(NB, bb - base) : NB) + K - 1;
      if (pos == need) {
        const i64 n = bb >= 0 ? std::min(NB, bb - base) : NB;
        const bool last = bb >= 0 && base + n >= bb;
        if (!last) std::copy(buf + NB, buf + NB + K - 1, tmp_.data());
        dispatch(ctx, slot, buf, n);
        if (last) break;
        if (stop && stop->load(std::memory_order_relaxed)) {
          wait_all(ctx);
          return false;
        }
        base += NB;
        slot = gpu::try_acquire();
        buf = slot >= 0 ? gpu::gaps(slot) : priv_.data();
        std::copy(tmp_.data(), tmp_.data() + K - 1, buf);
        pos = K - 1;
        continue;
      }
      const u64 p = it.next_prime();
      if (bb < 0 && p >= hi) bb = count;
      count++;
      buf[pos++] = (u16)(p - prev);
      prev = p;
    }
    wait_all(ctx);
    bodyPrimes = bb;
    bodyFull = ctx.full;
    gpuErr = ctx.err;
    return true;
  }

  Params P_;
  ChunkRunner cpu_;
  tri::SliceCPU slice_;
  std::vector<u16> priv_, tmp_;
  u64 gpuB_ = 0, cpuB_ = 0;
};
#endif

// one interface for both modes
class AnyRunner {
 public:
  explicit AnyRunner(const Params& P) : cpu_(P) {
#ifdef GILBREATH_GPU
    if (P.gpu) hy_.reset(new HybridRunner(P));
#endif
  }
  ChunkResult run(u64 s, u64 e, const std::atomic<bool>* stop) {
#ifdef GILBREATH_GPU
    if (hy_) return hy_->run(s, e, stop);
#endif
    return cpu_.run(s, e, stop);
  }
  u64 gpuBatches() const {
#ifdef GILBREATH_GPU
    if (hy_) return hy_->gpuBatches;
#endif
    return 0;
  }
  u64 cpuBatches() const {
#ifdef GILBREATH_GPU
    if (hy_) return hy_->cpuBatches;
#endif
    return 0;
  }

 private:
  ChunkRunner cpu_;
#ifdef GILBREATH_GPU
  std::unique_ptr<HybridRunner> hy_;
#endif
};

// ---------------------------------------------------------------- known data
// pi(10^n), n = 0..19
static const u64 PI_POW10[] = {0ULL, 4ULL, 25ULL, 168ULL, 1229ULL, 9592ULL, 78498ULL,
                               664579ULL, 5761455ULL, 50847534ULL, 455052511ULL,
                               4118054813ULL, 37607912018ULL, 346065536839ULL,
                               3204941750802ULL, 29844570422669ULL, 279238341033925ULL,
                               2623557157654233ULL, 24739954287740860ULL,
                               234057667276344607ULL};
// G(pi(10^n)) from OEIS A393110, n = 2..17 (index = n)
// a(16) = 969 (Delaveau; confirmed by Sponaugle), a(17) = 1199 (Sponaugle, Dec 2026)
static const int G_KNOWN_MAX = 17;
static const int G_POW10[] = {-1, -1, 5, 15, 35, 65, 95, 135, 175, 248, 329, 417, 481, 635, 693, 800, 969, 1199};

static int pow10_exp(u64 x) {
  int n = 0;
  if (x == 0) return -1;
  while (x % 10 == 0) { x /= 10; n++; }
  return x == 1 ? n : -1;
}

// ---------------------------------------------------------------- log file
struct Entry {
  u64 id = 0, start = 0, end = 0, primes = 0, first = 0, last = 0;
  int K = 0, full = 0, trunc = 0, col1 = -1;
  bool cap = false;
  double secs = 0;
  std::string when;
};

struct Log {
  std::string path;
  u64 width = 0;
  u64 target = 0;  // last "# target=" line, 0 if none
  u64 shard_i = 0, shard_n = 1;  // last "# shard=i/n" line (logs written with --shard)
  std::map<u64, Entry> good;    // chunk id -> valid result
  std::map<u64, Entry> capped;  // chunk id -> result that hit the row cap
  int bad_lines = 0;
};

static bool read_log(const std::string& path, Log& L, bool must_exist) {
  L = Log();
  L.path = path;
  FILE* f = fopen(path.c_str(), "r");
  if (!f) {
    if (must_exist) {
      fprintf(stderr, "Cannot open log file '%s'.\n", path.c_str());
      return false;
    }
    return true;
  }
  char line[1024];
  while (fgets(line, sizeof line, f)) {
    size_t n = strlen(line);
    if (n == 0) continue;
    bool complete = line[n - 1] == '\n';
    if (line[0] == '#') {
      const char* w = strstr(line, "width=");
      if (w) L.width = strtoull(w + 6, nullptr, 10);
      const char* t = strstr(line, "target=");
      if (t) L.target = strtoull(t + 7, nullptr, 10);
      const char* sh = strstr(line, "shard=");
      if (sh) {
        unsigned long long a, b;
        if (sscanf(sh + 6, "%llu/%llu", &a, &b) == 2 && b >= 1 && a < b) { L.shard_i = a; L.shard_n = b; }
      }
      continue;
    }
    if (!complete || strstr(line, " ok=1") == nullptr) {
      if (n > 1) L.bad_lines++;
      continue;
    }
    Entry E;
    bool have_id = false;
    char* save = nullptr;
    for (char* tok = strtok_r(line, " \t\n", &save); tok; tok = strtok_r(nullptr, " \t\n", &save)) {
      char* eq = strchr(tok, '=');
      if (!eq) continue;
      *eq = 0;
      const char* k = tok;
      const char* v = eq + 1;
      if (!strcmp(k, "chunk")) { E.id = strtoull(v, nullptr, 10); have_id = true; }
      else if (!strcmp(k, "start")) E.start = strtoull(v, nullptr, 10);
      else if (!strcmp(k, "end")) E.end = strtoull(v, nullptr, 10);
      else if (!strcmp(k, "K")) E.K = atoi(v);
      else if (!strcmp(k, "primes")) E.primes = strtoull(v, nullptr, 10);
      else if (!strcmp(k, "full")) E.full = atoi(v);
      else if (!strcmp(k, "trunc")) E.trunc = atoi(v);
      else if (!strcmp(k, "col1")) E.col1 = !strcmp(v, "ok") ? 1 : !strcmp(v, "FAIL") ? 0 : -1;
      else if (!strcmp(k, "cap")) E.cap = atoi(v) != 0;
      else if (!strcmp(k, "secs")) E.secs = atof(v);
      else if (!strcmp(k, "first")) E.first = strtoull(v, nullptr, 10);
      else if (!strcmp(k, "last")) E.last = strtoull(v, nullptr, 10);
      else if (!strcmp(k, "when")) E.when = v;
    }
    if (!have_id) { L.bad_lines++; continue; }
    if (E.cap) L.capped[E.id] = E;
    else { L.good[E.id] = E; L.capped.erase(E.id); }
  }
  fclose(f);
  return true;
}

static std::string format_entry(const Entry& E) {
  char buf[640];
  snprintf(buf, sizeof buf,
           "chunk=%llu start=%llu end=%llu K=%d primes=%llu full=%d trunc=%d col1=%s cap=%d "
           "secs=%.1f first=%llu last=%llu when=%s ok=1\n",
           (unsigned long long)E.id, (unsigned long long)E.start, (unsigned long long)E.end, E.K,
           (unsigned long long)E.primes, E.full, E.trunc,
           E.col1 == 1 ? "ok" : E.col1 == 0 ? "FAIL" : "na", E.cap ? 1 : 0, E.secs,
           (unsigned long long)E.first, (unsigned long long)E.last, E.when.c_str());
  return buf;
}

// ---------------------------------------------------------------- summary
struct Milestone {
  u64 x;
  int G;
  u64 primes;
};

struct Summary {
  u64 width = 0, done = 0, prefix = 0;  // prefix = chunks 0..prefix-1 all done
  u64 primes_prefix = 0;
  int G_prefix = -1;
  int max_full = 0;
  u64 max_full_id = 0;
  bool col1_fail = false, col1_ok = false;
  std::vector<Milestone> milestones;
  double secs = 0;
};

static Summary summarize(const Log& L) {
  Summary S;
  S.width = L.width;
  S.done = L.good.size();
  for (auto& kv : L.good) {
    S.secs += kv.second.secs;
    if (kv.second.full > S.max_full) { S.max_full = kv.second.full; S.max_full_id = kv.first; }
    if (kv.second.col1 == 0) S.col1_fail = true;
  }
  auto c0 = L.good.find(0);
  S.col1_ok = c0 != L.good.end() && c0->second.col1 == 1;
  int run_full = 0;
  u64 run_primes = 0;
  u64 id = 0;
  for (auto it = L.good.begin(); it != L.good.end() && it->first == id; ++it, ++id) {
    const Entry& E = it->second;
    int G = std::max(run_full, E.trunc) + 1;
    run_primes += E.primes;
    u64 x = (id + 1) * L.width;
    S.prefix = id + 1;
    S.primes_prefix = run_primes;
    S.G_prefix = G;
    int n = pow10_exp(x);
    if (n >= 0) S.milestones.push_back({x, G, run_primes});
    run_full = std::max(run_full, E.full);
  }
  return S;
}

static void print_summary(const Summary& S, u64 target) {
  u64 total = target / S.width;
  printf("Chunks done:   %s of %s (%.3f%%), chunk width %s\n", commas(S.done).c_str(),
         commas(total).c_str(), total ? 100.0 * S.done / total : 0.0, sci(S.width).c_str());
  printf("CPU time used: %s across all threads\n", hms(S.secs).c_str());
  if (S.col1_fail)
    printf("\n*** COLUMN-1 FAILURE RECORDED: some d_k(1) != 1. Check the log. ***\n\n");
  if (S.prefix == 0) {
    printf("Verified range: nothing yet (chunk 0 not done)\n");
    return;
  }
  u64 X = S.prefix * S.width;
  printf("Verified range: all primes below %s (%s primes)\n", sci(X).c_str(),
         commas(S.primes_prefix).c_str());
  printf("Depth:         G(pi(%s)) = %d   [first column = 1: %s]\n", sci(X).c_str(), S.G_prefix,
         S.col1_ok ? "checked" : "NOT checked");
  printf("Deepest row with an entry > 2 anywhere so far: %d (chunk %llu)\n", S.max_full,
         (unsigned long long)S.max_full_id);
  if (!S.milestones.empty()) {
    printf("\nMilestones:\n");
    for (auto& m : S.milestones) {
      int n = pow10_exp(m.x);
      std::string check;
      if (n >= 0 && n <= 19) {
        check += m.primes == PI_POW10[n] ? "  pi ok" : "  PI MISMATCH (expected " + commas(PI_POW10[n]) + ")";
        if (n >= 2 && n <= G_KNOWN_MAX)
          check += m.G == G_POW10[n] ? ", G matches OEIS" : ", G DIFFERS FROM OEIS (" + std::to_string(G_POW10[n]) + ")";
        else
          check += ", G is a new value";
      }
      printf("  G(pi(%s)) = %d   primes = %s%s\n", sci(m.x).c_str(), m.G, commas(m.primes).c_str(),
             check.c_str());
    }
  }
  if (X > 1500000000000000ULL)
    printf("\nThis is past 1.5e15, the range J. F. Colonna published (March 2026); see OEIS A393110 for later, larger searches.\n");
}

// Progress of one shard's log: every chunk of this shard below `reach` is done.
struct ShardSummary {
  u64 done = 0, total = 0, reach = 0, primes = 0, max_full_id = 0;
  int max_full = 0;
  double secs = 0;
};

static ShardSummary summarize_shard(const Log& L, u64 target) {
  ShardSummary S;
  u64 n = L.shard_n, i = L.shard_i, lim = target / L.width;
  S.total = lim > i ? (lim - i + n - 1) / n : 0;
  for (auto& kv : L.good) {
    if (kv.first % n != i) continue;
    S.done++;
    S.primes += kv.second.primes;
    S.secs += kv.second.secs;
    if (kv.second.full > S.max_full) { S.max_full = kv.second.full; S.max_full_id = kv.first; }
  }
  u64 id = i;
  while (L.good.count(id)) id += n;
  S.reach = std::min(id * L.width, lim * L.width);
  return S;
}

static void print_shard_summary(const Log& L, u64 target) {
  ShardSummary S = summarize_shard(L, target);
  printf("This log is shard %llu of %llu: it does every %llu%s chunk of width %s.\n\n",
         (unsigned long long)L.shard_i, (unsigned long long)L.shard_n, (unsigned long long)L.shard_n,
         L.shard_n == 2 ? "nd" : L.shard_n == 3 ? "rd" : "th", sci(L.width).c_str());
  printf("Chunks done:     %s of %s (%.3f%%)\n", commas(S.done).c_str(), commas(S.total).c_str(),
         S.total ? 100.0 * S.done / S.total : 0.0);
  printf("CPU time used:   %s across all threads\n", hms(S.secs).c_str());
  printf("Reached:         every chunk of this shard below %s is done\n", sci(S.reach).c_str());
  printf("Primes counted:  %s (in this shard's chunks)\n", commas(S.primes).c_str());
  if (S.done)
    printf("Deepest row with an entry > 2 in this shard: %d (chunk %llu)\n", S.max_full,
           (unsigned long long)S.max_full_id);
  printf("\nThe overall depth G and the milestones need every shard's chunks. Combine the logs:\n"
         "   ./gilbreath merge a17-s0.log a17-s1.log ... --out all.log\n"
         "   ./gilbreath status --log all.log\n");
}

// ---------------------------------------------------------------- options
struct Opts {
  std::string log = "gilbreath.log";
  u64 width = 0;  // 0 = from log or default
  u64 target = 0; // 0 = from log, else default
  bool target_set = false;
  int threads = 0;
  double hours = 0;
  std::string until;
  Params P;
  u64 at = 0;
  bool keep_going = false;
  bool now = false;
  u64 shard_i = 0, shard_n = 1;  // --shard i/n: only chunks with id % n == i
  std::string out;               // merge: output file
  std::vector<std::string> inputs;  // merge: input logs
};

static const u64 DEFAULT_WIDTH = 100000000000ULL;        // 1e11
static const u64 DEFAULT_TARGET = 10000000000000000ULL;  // 1e16
static const u64 MAX_TARGET = 1000000000000000000ULL;    // 1e18
static const u64 RECORD = 1500000000000000ULL;           // 1.5e15 (Colonna, March 2026)

static void usage() {
  printf(
      "gilbreath %s - resumable verifier for the Proth-Gilbreath conjecture\n\n"
      "Commands:\n"
      "  ./gilbreath run      [options]   start or continue (shows a progress bar)\n"
      "  ./gilbreath stop                 from another window: finish current chunks, then stop\n"
      "  ./gilbreath stop --now           from another window: stop immediately\n"
      "  ./gilbreath status               progress, verified range and depth\n"
      "  ./gilbreath bench    --at X      time one batch of chunks at height X\n"
      "  ./gilbreath selftest [--gpu]     correctness checks (about a minute; --gpu adds GPU checks)\n"
      "  ./gilbreath merge A.log B.log ... --out ALL.log\n"
      "                                   combine logs (e.g. from several machines), checking that\n"
      "                                   chunks found in more than one log agree\n\n"
      "Stopping a run:\n"
      "  Ctrl-C once   finish the chunks in progress, then stop (nothing lost)\n"
      "  Ctrl-C twice  stop immediately (only chunks in progress are lost)\n"
      "  ./gilbreath stop [--now]  the same, from another Terminal window\n"
      "  --until HH:MM / --hours H  stop by itself (finishes chunks in progress)\n\n"
      "Options for run:\n"
      "  --until HH:MM     stop at this local time (next occurrence)\n"
      "  --hours H         stop after H hours\n"
      "  --target X        how far to go (default 1e16). It is remembered in the log,\n"
      "                    so set it once, e.g. --target 1e17 to go further.\n"
      "  --keep-going      when the target is reached, carry on to 10x the target\n"
      "  --shard i/n       split the work over n machines: this one does chunks with\n"
      "                    number %% n == i (i = 0..n-1). Give each machine its own log,\n"
      "                    then combine them with  ./gilbreath merge\n"
      "  --threads N       worker threads (default: all cores)\n"
      "  --log FILE        results log (default gilbreath.log)\n"
      "  --width W         chunk width, only when creating a new log (default 1e11)\n"
      "  --cap K           rows tracked per chunk (default 1280)\n"
      "  --block B         primes per block (default 8192, must be > cap)\n"
      "  --no-skip         disable the quiet-row shortcut (slow cross-check)\n"
      "  --gpu             also use the GPU (needs a build with: make gpu)\n"
      "  --gpu-slots N     GPU batches in flight (default 6)\n\n"
      "Numbers may be written as 1e16, 1.5e15, 10^16 or plain digits.\n",
      VERSION);
}

static bool parse_opts(int argc, char** argv, int first, Opts& O) {
  for (int i = first; i < argc; i++) {
    std::string a = argv[i];
    auto need = [&](u64& v) {
      if (i + 1 >= argc || !parse_u64(argv[i + 1], v)) {
        fprintf(stderr, "Bad or missing number after %s\n", a.c_str());
        return false;
      }
      i++;
      return true;
    };
    u64 v;
    if (a == "--log" && i + 1 < argc) O.log = argv[++i];
    else if (a == "--width") { if (!need(O.width)) return false; }
    else if (a == "--target") { if (!need(O.target)) return false; O.target_set = true; }
    else if (a == "--at") { if (!need(O.at)) return false; }
    else if (a == "--threads") { if (!need(v)) return false; O.threads = (int)v; }
    else if (a == "--cap") { if (!need(v)) return false; O.P.K = (int)v; }
    else if (a == "--block") { if (!need(v)) return false; O.P.B = (int)v; }
    else if (a == "--hours" && i + 1 < argc) O.hours = atof(argv[++i]);
    else if (a == "--until" && i + 1 < argc) O.until = argv[++i];
    else if (a == "--no-skip") O.P.skip = false;
    else if (a == "--gpu") O.P.gpu = true;
    else if (a == "--gpu-slots") { if (!need(v)) return false; O.P.gpuSlots = (int)v; }
    else if (a == "--gpu-batch") { if (!need(v)) return false; O.P.gpuBatch = (i64)v; }
    else if (a == "--keep-going") O.keep_going = true;
    else if (a == "--now") O.now = true;
    else if (a == "--out" && i + 1 < argc) O.out = argv[++i];
    else if (a == "--shard" && i + 1 < argc) {
      unsigned long long si, sn;
      if (sscanf(argv[++i], "%llu/%llu", &si, &sn) != 2 || sn < 1 || si >= sn) {
        fprintf(stderr, "--shard needs the form i/n with 0 <= i < n, e.g. --shard 0/4\n");
        return false;
      }
      O.shard_i = si; O.shard_n = sn;
    }
    else if (a.size() && a[0] != '-') O.inputs.push_back(a);
    else {
      fprintf(stderr, "Unknown option: %s (try ./gilbreath help)\n", a.c_str());
      return false;
    }
  }
  if (O.P.K < 8 || O.P.K > 30000) { fprintf(stderr, "--cap must be between 8 and 30000\n"); return false; }
  if (O.P.B < O.P.K + 1) O.P.B = O.P.K + 1;
  if (O.threads <= 0) O.threads = (int)std::max(1u, std::thread::hardware_concurrency());
  return true;
}

static double deadline_from(const Opts& O) {
  double now = wall();
  double dl = 0;
  if (O.hours > 0) dl = now + O.hours * 3600;
  if (!O.until.empty()) {
    int hh, mm;
    if (sscanf(O.until.c_str(), "%d:%d", &hh, &mm) != 2 || hh < 0 || hh > 23 || mm < 0 || mm > 59) {
      fprintf(stderr, "--until expects HH:MM, e.g. --until 07:30\n");
      exit(1);
    }
    time_t t = time(nullptr);
    struct tm lt;
    localtime_r(&t, &lt);
    lt.tm_hour = hh;
    lt.tm_min = mm;
    lt.tm_sec = 0;
    lt.tm_isdst = -1;
    time_t target = mktime(&lt);
    if (target <= t) target += 24 * 3600;
    double d = now + difftime(target, t);
    dl = dl > 0 ? std::min(dl, d) : d;
  }
  return dl;
}

static std::string stop_file(const std::string& log) { return log + ".stop"; }

static bool file_exists(const std::string& p) {
  struct stat st;
  return stat(p.c_str(), &st) == 0;
}

// is a run currently holding the log?
static bool run_active(const std::string& log) {
  int fd = open(log.c_str(), O_RDONLY);
  if (fd < 0) return false;
  bool active = flock(fd, LOCK_SH | LOCK_NB) != 0;
  close(fd);
  return active;
}

static u64 effective_target(const Opts& O, const Log& L) {
  if (O.target_set) return O.target;
  if (L.target) return L.target;
  return DEFAULT_TARGET;
}

// ---------------------------------------------------------------- progress bar
static int term_cols() {
  struct winsize ws;
  if (ioctl(STDOUT_FILENO, TIOCGWINSZ, &ws) == 0 && ws.ws_col > 20) return ws.ws_col;
  return 100;
}

static size_t visible_len(const std::string& s) {
  size_t n = 0;
  for (unsigned char c : s)
    if ((c & 0xC0) != 0x80) n++;
  return n;
}

static std::string bar_str(double frac, int cells) {
  static const char* parts[] = {"", "▏", "▎", "▍", "▌", "▋", "▊", "▉"};
  frac = std::min(1.0, std::max(0.0, frac));
  int eighths = (int)(frac * cells * 8);
  std::string s;
  int full = eighths / 8;
  for (int i = 0; i < full; i++) s += "█";
  int used = full;
  if (full < cells) {
    s += parts[eighths % 8];
    if (eighths % 8) used++;
  }
  for (int i = used; i < cells; i++) s += "░";
  return s;
}


// start the GPU if --gpu was given; prints what happened
static bool gpu_setup(const Params& P) {
  if (!P.gpu) return true;
#ifdef GILBREATH_GPU
  std::string info;
  if (!gpu::init(P.K, P.gpuSlots, P.gpuBatch, P.gpuSlice, info)) {
    fprintf(stderr, "GPU could not be started: %s\n", info.c_str());
    return false;
  }
  printf("GPU: %s (%d batches in flight)\n", info.c_str(), P.gpuSlots);
  return true;
#else
  fprintf(stderr, "This build has no GPU support. Build it with:  make gpu\n");
  return false;
#endif
}

static std::atomic<u64> g_gpuBatches{0}, g_cpuBatches{0};

// ---------------------------------------------------------------- run
struct RunState {
  std::mutex mu;  // guards everything below and all printing
  Log L;
  std::deque<u64> queue;
  u64 target = 0;
  u64 limit = 0;  // chunk ids below target: 0 .. limit-1
  u64 total = 0;  // of those, the ones this machine does (all of them without --shard)
  u64 shard_i = 0, shard_n = 1;
  u64 shard_next = 0;  // smallest own chunk id not yet done (shard mode)
  bool mine(u64 id) const { return id % shard_n == shard_i; }
  u64 count_mine(u64 lim) const { return lim > shard_i ? (lim - shard_i + shard_n - 1) / shard_n : 0; }
  u64 done_below_target = 0;
  u64 prefix = 0;  // chunks 0..prefix-1 all done
  int run_full = 0, G = -1;
  int fd = -1;
  bool tty = false;
  bool bar_shown = false;
  int active = 0;
  u64 session_done = 0;
  double session_numbers = 0;
};

static void clear_bar(RunState& S) {
  if (S.tty && S.bar_shown) {
    fputs("\r\033[K", stdout);
    S.bar_shown = false;
  }
}

static void announce(RunState& S, const std::string& msg) {
  clear_bar(S);
  printf("%s %s\n", now_iso().c_str() + 11, msg.c_str());
  fflush(stdout);
}

static void fill_queue(RunState& S, u64 from_id, u64 to_id, int K) {
  for (u64 id = from_id; id < to_id; id++) {
    if (!S.mine(id)) continue;
    if (S.L.good.count(id)) continue;
    auto c = S.L.capped.find(id);
    if (c != S.L.capped.end() && c->second.K >= K) continue;  // needs a larger --cap
    S.queue.push_back(id);
  }
}

static bool append_line(RunState& S, const std::string& line) {
  if (write(S.fd, line.data(), line.size()) < 0) return false;
  fsync(S.fd);
  return true;
}

static void advance_prefix(RunState& S, u64 W, bool loud = true) {
  for (;;) {
    auto it = S.L.good.find(S.prefix);
    if (it == S.L.good.end()) return;
    const Entry& E = it->second;
    u64 before = S.prefix * W;
    S.G = std::max(S.run_full, E.trunc) + 1;
    S.run_full = std::max(S.run_full, E.full);
    S.prefix++;
    u64 X = S.prefix * W;
    int n = pow10_exp(X);
    if (loud && n >= 0 && X > W) {
      std::string m = "Milestone: every prime below " + sci(X) + " verified. G(pi(" + sci(X) + ")) = " +
                      std::to_string(S.G);
      if (n <= G_KNOWN_MAX) m += S.G == G_POW10[n] ? " (matches OEIS A393110)" : " (DIFFERS from OEIS A393110 - check!)";
      else m += " - a new value, not published before";
      announce(S, m);
    }
    if (loud && before < RECORD && X >= RECORD)
      announce(S, "Passed 1.5e15, the range J. F. Colonna published (March 2026). Everything below " + sci(X) +
                      " is now verified.");
  }
}

static void advance_shard(RunState& S) {
  while (S.L.good.count(S.shard_next)) S.shard_next += S.shard_n;
}

static int cmd_run(const Opts& O) {
  RunState S;
  if (!read_log(O.log, S.L, false)) return 1;
  Log& L = S.L;
  bool fresh = L.width == 0;
  if (fresh) {
    L.width = O.width ? O.width : DEFAULT_WIDTH;
  } else if (O.width && O.width != L.width) {
    fprintf(stderr, "This log uses chunk width %s; --width %s does not match.\n", sci(L.width).c_str(),
            sci(O.width).c_str());
    return 1;
  }
  const u64 W = L.width;
  S.target = effective_target(O, L);
  if (S.target == 0 || S.target % W != 0 || S.target > MAX_TARGET) {
    fprintf(stderr, "--target must be a multiple of the chunk width (%s), at most 1e18.\n", sci(W).c_str());
    return 1;
  }

  S.fd = open(O.log.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
  if (S.fd < 0) { perror("open log"); return 1; }
  if (flock(S.fd, LOCK_EX | LOCK_NB) != 0) {
    fprintf(stderr, "A run is already using %s. To stop it: ./gilbreath stop\n", O.log.c_str());
    return 1;
  }
  {
    struct stat st;
    fstat(S.fd, &st);
    if (fresh && st.st_size == 0) {
      append_line(S, "# gilbreath-log v1 width=" + std::to_string(W) + " created=" + now_iso() + "\n");
    } else if (st.st_size > 0) {
      // make sure a half-written last line cannot merge with the next one
      char c = '\n';
      int rfd = open(O.log.c_str(), O_RDONLY);
      if (rfd >= 0) {
        if (pread(rfd, &c, 1, st.st_size - 1) == 1 && c != '\n') append_line(S, "\n");
        close(rfd);
      }
    }
    if (S.target != L.target) {
      append_line(S, "# target=" + std::to_string(S.target) + " set=" + now_iso() + "\n");
      L.target = S.target;
    }
  }
  unlink(stop_file(O.log).c_str());  // clear any stale stop request

  S.shard_i = O.shard_i;
  S.shard_n = O.shard_n;
  if (S.shard_n > 1) append_line(S, "# shard=" + std::to_string(S.shard_i) + "/" + std::to_string(S.shard_n) +
                                        " started=" + now_iso() + "\n");
  S.shard_next = S.shard_i;
  advance_shard(S);
  S.limit = S.target / W;
  S.total = S.count_mine(S.limit);
  fill_queue(S, 0, S.limit, O.P.K);
  for (auto& kv : L.good)
    if (kv.first < S.limit && S.mine(kv.first)) S.done_below_target++;
  advance_prefix(S, W, false);  // catch up silently with what is already done
  S.tty = isatty(STDOUT_FILENO);

  printf("gilbreath %s | %d threads | target %s | chunk width %s | log %s", VERSION, O.threads,
         sci(S.target).c_str(), sci(W).c_str(), O.log.c_str());
  if (S.shard_n > 1)
    printf(" | shard %llu of %llu (every %llu%s chunk)", (unsigned long long)S.shard_i,
           (unsigned long long)S.shard_n, (unsigned long long)S.shard_n,
           S.shard_n == 2 ? "nd" : S.shard_n == 3 ? "rd" : "th");
  printf("\n");
  printf("Done so far: %s of %s chunks", commas(S.done_below_target).c_str(), commas(S.total).c_str());
  if (S.prefix) printf(" | every prime below %s verified, G = %d", sci(S.prefix * W).c_str(), S.G);
  printf("\n");
  if (!L.capped.empty())
    printf("Note: %zu chunk(s) hit the row cap; rerun with --cap %d to redo them.\n", L.capped.size(),
           O.P.K * 2);

  bool keep_going = O.keep_going;
  if (S.queue.empty() && !keep_going) {
    printf("\nThe target %s is already reached.\n", sci(S.target).c_str());
    if (S.target * 10 <= MAX_TARGET)
      printf("To dive further:  ./gilbreath run --target %s   (add --until 07:30 for overnight)\n",
             sci(S.target * 10).c_str());
    return 0;
  }

  double deadline = deadline_from(O);
  if (deadline > 0) {
    time_t t = time(nullptr) + (time_t)(deadline - wall());
    struct tm lt;
    localtime_r(&t, &lt);
    char buf[16];
    strftime(buf, sizeof buf, "%H:%M", &lt);
    printf("Stops by itself at %s (finishing the chunks in progress).\n", buf);
  }
  printf("To stop: Ctrl-C here, or  ./gilbreath stop  in another window. Finished chunks are always saved.\n\n");
  fflush(stdout);

  if (!gpu_setup(O.P)) return 1;
  signal(SIGINT, on_signal);
  signal(SIGTERM, on_signal);
  signal(SIGHUP, on_signal);
  signal(SIGPIPE, SIG_IGN);

  std::atomic<int> live{0};
  double t_start = wall();

  auto worker = [&]() {
    AnyRunner runner(O.P);
    for (;;) {
      u64 id;
      {
        std::lock_guard<std::mutex> g(S.mu);
        if (g_drain.load()) break;
        if (S.queue.empty() && keep_going && S.target * 10 <= MAX_TARGET) {
          u64 old_limit = S.limit;
          S.target *= 10;
          S.limit = S.target / W;
          S.total = S.count_mine(S.limit);
          append_line(S, "# target=" + std::to_string(S.target) + " set=" + now_iso() + "\n");
          S.L.target = S.target;
          for (auto& kv : S.L.good)
            if (kv.first >= old_limit && kv.first < S.limit && S.mine(kv.first)) S.done_below_target++;
          fill_queue(S, old_limit, S.limit, O.P.K);
          announce(S, "Target reached; --keep-going: continuing to " + sci(S.target) + ".");
        }
        if (S.queue.empty()) break;
        id = S.queue.front();
        S.queue.pop_front();
        S.active++;
      }
      u64 s = id * W, e = s + W;
      double t0 = wall();
      ChunkResult R = runner.run(s, e, &g_stop);
      double dt = wall() - t0;
      std::lock_guard<std::mutex> g(S.mu);
      S.active--;
      if (R.aborted) break;
      Entry E;
      E.id = id; E.start = s; E.end = e; E.K = O.P.K; E.primes = R.primes;
      E.full = R.full; E.trunc = R.trunc; E.col1 = R.col1; E.cap = R.cap;
      E.secs = dt; E.first = R.first; E.last = R.last; E.when = now_iso();
      if (!append_line(S, format_entry(E))) {
        perror("write log");
        g_drain = g_stop = true;
        break;
      }
      if (E.cap) {
        S.L.capped[id] = E;
        announce(S, "Chunk " + std::to_string(id) + " reached the row cap (" + std::to_string(O.P.K) +
                        "); redo it later with --cap " + std::to_string(O.P.K * 2) + ".");
      } else {
        S.L.good[id] = E;
        S.done_below_target++;
        S.session_done++;
        S.session_numbers += (double)W;
        advance_prefix(S, W);
        if (S.shard_n > 1) advance_shard(S);
      }
      if (R.col1 == 0)
        announce(S, "*** d_k(1) != 1 found in chunk 0: a counterexample or a bug. See the log. ***");
    }
    g_gpuBatches += runner.gpuBatches();
    g_cpuBatches += runner.cpuBatches();
    live--;
  };

  std::vector<std::thread> pool;
  live = O.threads;
  for (int t = 0; t < O.threads; t++) pool.emplace_back(worker);

  const std::string sf = stop_file(O.log);
  double last_draw = 0, last_line = wall();
  bool told_deadline = false, told_stopfile = false;
  while (live.load() > 0) {
    std::this_thread::sleep_for(std::chrono::milliseconds(200));
    if (!told_stopfile && file_exists(sf)) {
      told_stopfile = true;
      FILE* f = fopen(sf.c_str(), "r");
      char buf[16] = {0};
      if (f) { if (!fgets(buf, sizeof buf, f)) buf[0] = 0; fclose(f); }
      std::lock_guard<std::mutex> g(S.mu);
      g_drain = true;
      if (!strncmp(buf, "now", 3)) {
        g_stop = true;
        announce(S, "Stop requested (now). Chunks in progress are dropped; finished chunks are saved.");
      } else {
        announce(S, "Stop requested. Finishing the chunks in progress, then stopping.");
      }
    }
    if (deadline > 0 && !told_deadline && wall() >= deadline) {
      told_deadline = true;
      g_drain = true;
      std::lock_guard<std::mutex> g(S.mu);
      announce(S, "Stop time reached. Finishing the chunks in progress, then stopping.");
    }
    double now = wall();
    bool draw = S.tty ? now - last_draw >= 1.0 : now - last_line >= 60.0;
    if (!draw) continue;
    last_draw = last_line = now;
    std::lock_guard<std::mutex> g(S.mu);
    double el = now - t_start;
    double rate = el > 0 ? S.session_numbers / el : 0;
    double frac = S.total ? (double)S.done_below_target / S.total : 0;
    std::vector<std::string> f;
    char buf[160];
    snprintf(buf, sizeof buf, "%.3f%%", 100 * frac);
    f.push_back(buf);
    f.push_back(commas(S.done_below_target) + "/" + commas(S.total) + " chunks");
    if (S.shard_n > 1)
      f.push_back("shard " + std::to_string(S.shard_i) + "/" + std::to_string(S.shard_n) + " reached " +
                  sci(std::min(S.shard_next, S.limit) * W));
    else
      f.push_back(S.prefix ? "verified < " + sci(S.prefix * W) + "  G=" + std::to_string(S.G) : "verified < 0");
    if (S.session_done >= 1 && rate > 0) {
      double left = (double)(S.total - S.done_below_target) * W / rate;
      f.push_back("ETA " + hms(left) + " of running");
    } else {
      f.push_back("measuring speed...");
    }
    if (g_drain.load())
      f.push_back("stopping: " + std::to_string(S.active) + " chunk(s) finishing");
    else if (deadline > 0)
      f.push_back("stops in " + hms(deadline - now));
    std::string line;
    if (S.tty) {
      int cols = term_cols() - 1;
      int cells = cols >= 110 ? 30 : 20;
      line = "[" + bar_str(frac, cells) + "]";
      for (auto& x : f) {
        std::string next = line + " | " + x;
        if ((int)visible_len(next) > cols) break;
        line = next;
      }
      fputs("\r\033[K", stdout);
      fputs(line.c_str(), stdout);
      S.bar_shown = true;
    } else {
      line = now_iso().substr(11);
      for (auto& x : f) line += " | " + x;
      puts(line.c_str());
    }
    fflush(stdout);
  }
  for (auto& th : pool) th.join();
  unlink(sf.c_str());

  clear_bar(S);
  double el = wall() - t_start;
  printf("\nSession finished: %s chunks in %s.\n", commas(S.session_done).c_str(), hms(el).c_str());
  if (O.P.gpu && g_gpuBatches + g_cpuBatches > 0)
    printf("GPU share of the chunk interiors: %.0f%% of batches\n",
           100.0 * g_gpuBatches / (double)(g_gpuBatches + g_cpuBatches));
  printf("\n");
  bool reached = S.done_below_target >= S.total && S.L.capped.empty();
  if (S.shard_n > 1) {
    close(S.fd);
    printf("Shard %llu/%llu: %s of %s chunks done; every chunk of this shard below %s is done.\n",
           (unsigned long long)S.shard_i, (unsigned long long)S.shard_n, commas(S.done_below_target).c_str(),
           commas(S.total).c_str(), sci(std::min(S.shard_next, S.limit) * W).c_str());
    if (reached)
      printf("This shard is complete. When every shard is, combine the logs:\n"
             "   ./gilbreath merge a17-s0.log a17-s1.log ... --out all.log\n"
             "   ./gilbreath status --log all.log\n");
    else
      printf("To carry on, run the same command again.\n");
    return 0;
  }
  Summary Sum = summarize(S.L);
  print_summary(Sum, S.target);
  close(S.fd);
  printf("\n");
  if (reached) {
    printf("================================================================\n");
    printf(" Target reached: every prime below %s is verified.\n", sci(S.target).c_str());
    if (S.target * 10 <= MAX_TARGET) {
      printf(" To dive further (your log keeps everything and simply continues):\n");
      printf("   caffeinate -i ./gilbreath run --target %s --until 07:30\n", sci(S.target * 10).c_str());
    }
    printf("================================================================\n");
  } else {
    printf("To carry on, run the same command again, e.g.\n");
    printf("   caffeinate -i ./gilbreath run --until 07:30\n");
  }
  return 0;
}

static int cmd_stop(const Opts& O) {
  if (!file_exists(O.log)) {
    fprintf(stderr, "No %s in this folder. Run this from the folder you started the run in.\n", O.log.c_str());
    return 1;
  }
  if (!run_active(O.log)) {
    printf("No run is active, so there is nothing to stop.\n");
    return 0;
  }
  FILE* f = fopen(stop_file(O.log).c_str(), "w");
  if (!f) { perror("stop"); return 1; }
  fputs(O.now ? "now\n" : "drain\n", f);
  fclose(f);
  if (O.now)
    printf("Asked the run to stop immediately. It will exit within a second or two.\n");
  else
    printf("Asked the run to stop. It will finish the chunks in progress (a minute or two) and exit.\n"
           "Use  ./gilbreath stop --now  to stop immediately instead.\n");
  return 0;
}

static int cmd_status(const Opts& O) {
  Log L;
  if (!read_log(O.log, L, true)) return 1;
  if (L.width == 0) { fprintf(stderr, "Log has no header.\n"); return 1; }
  if (run_active(O.log)) printf("A run is active right now.\n\n");
  if (L.shard_n > 1) {
    print_shard_summary(L, effective_target(O, L));
    return 0;
  }
  Summary S = summarize(L);
  print_summary(S, effective_target(O, L));
  if (!L.capped.empty()) {
    printf("\n%zu chunk(s) hit the row cap and need a rerun with a larger --cap:", L.capped.size());
    int n = 0;
    for (auto& kv : L.capped) { if (n++ < 10) printf(" %llu", (unsigned long long)kv.first); }
    printf("\n");
  }
  if (L.bad_lines) printf("\n(%d incomplete line(s) ignored, e.g. from a crash mid-write; harmless.)\n", L.bad_lines);
  u64 T = effective_target(O, L);
  if (S.done >= T / L.width && T * 10 <= MAX_TARGET)
    printf("\nTarget %s reached. To dive further:  ./gilbreath run --target %s\n", sci(T).c_str(),
           sci(T * 10).c_str());
  return 0;
}

// ---------------------------------------------------------------- bench
static int cmd_bench(const Opts& O) {
  if (O.at == 0) { fprintf(stderr, "bench needs --at X, e.g. --at 1e16\n"); return 1; }
  u64 W = O.width ? O.width : 10000000000ULL;  // 1e10 per thread by default
  int T = O.threads;
  if (!gpu_setup(O.P)) return 1;
  printf("Benchmark%s: %d threads, each one chunk of width %s starting at %s ...\n", O.P.gpu ? " (CPU+GPU)" : " (CPU only)",
         T, sci(W).c_str(), sci(O.at).c_str());
  fflush(stdout);
  std::vector<ChunkResult> res(T);
  std::vector<double> secs(T);
  double t0 = wall();
  std::vector<std::thread> pool;
  for (int t = 0; t < T; t++)
    pool.emplace_back([&, t]() {
      AnyRunner r(O.P);
      double a = wall();
      res[t] = r.run(O.at + (u64)t * W, O.at + (u64)(t + 1) * W, nullptr);
      secs[t] = wall() - a;
    });
  for (auto& th : pool) th.join();
  double dt = wall() - t0;
  u64 primes = 0;
  int depth = 0;
  for (auto& r : res) { primes += r.primes; depth = std::max(depth, r.full); }
  double rate = (double)W * T / dt;
  printf("Wall time %.1f s | %s primes | %.3e numbers/s | %.3e primes/s | local depth %d\n", dt,
         commas(primes).c_str(), rate, primes / dt, depth);
  printf("At this speed (all cores, flat out):\n");
  for (u64 x : {1000000000000000ULL, 2000000000000000ULL, 10000000000000000ULL, 100000000000000000ULL}) {
    double h = x / rate / 3600;
    printf("  0 -> %-6s : about %7.0f hours (%5.1f nights of 8h)%s\n", sci(x).c_str(), h, h / 8,
           x < O.at ? "  [overestimate: lower ranges are faster]"
                    : x > O.at * 2 ? "  [underestimate: higher ranges are slower]" : "");
  }
  return 0;
}

// ---------------------------------------------------------------- selftest
static std::vector<u64> small_primes(u64 n) {
  std::vector<char> c(n + 1, 1);
  std::vector<u64> p;
  for (u64 i = 2; i <= n; i++) {
    if (!c[i]) continue;
    p.push_back(i);
    for (u64 j = i * i; j <= n; j += i) c[j] = 0;
  }
  return p;
}

// G for the first N primes, straight from the definition
static int brute_G(const std::vector<u64>& primes, size_t N) {
  std::vector<i64> row(primes.begin(), primes.begin() + N);
  for (int k = 1; k < (int)N; k++) {
    for (size_t i = 0; i + 1 < row.size(); i++) row[i] = std::llabs(row[i] - row[i + 1]);
    row.pop_back();
    if (row[0] != 1) return -1000000 - k;  // counterexample (never happens)
    bool ok = true;
    for (size_t j = 1; j < row.size(); j++)
      if (row[j] != 0 && row[j] != 2) { ok = false; break; }
    if (ok) return k;
  }
  return (int)N;
}

// full/trunc for one chunk, straight from the definition
static void brute_chunk(u64 s, u64 e, int K, int& full, int& trunc, u64& count) {
  primesieve::iterator it;
  it.jump_to(s);
  std::vector<i64> q;
  i64 b = -1;
  while (true) {
    u64 p = it.next_prime();
    if (b < 0 && p >= e) b = (i64)q.size();
    q.push_back((i64)p);
    if (b >= 0 && (i64)q.size() >= b + K) break;
  }
  bool chunk0 = s <= 2;
  full = trunc = 0;
  count = (u64)b;
  std::vector<i64> row = q;
  for (int k = 1; k <= K; k++) {
    for (size_t i = 0; i + 1 < row.size(); i++) row[i] = std::llabs(row[i] - row[i + 1]);
    row.pop_back();
    for (i64 j = 0; j < (i64)row.size() && j < b; j++) {
      if (chunk0 && j == 0) continue;
      if (row[j] > 2) {
        full = std::max(full, k);
        if (j + k <= b - 1) trunc = std::max(trunc, k);
      }
    }
  }
}

// G(pi(X)) with the chunked machinery
static int fast_G(u64 X, u64 W, const Params& P, u64& primes, double& secs) {
  u64 n = X / W;
  std::vector<ChunkResult> res(n);
  std::atomic<u64> next{0};
  double t0 = wall();
  int T = (int)std::max(1u, std::thread::hardware_concurrency());
  std::vector<std::thread> pool;
  for (int t = 0; t < T; t++)
    pool.emplace_back([&]() {
      ChunkRunner r(P);
      for (;;) {
        u64 i = next++;
        if (i >= n) return;
        res[i] = r.run(i * W, (i + 1) * W, nullptr);
      }
    });
  for (auto& th : pool) th.join();
  secs = wall() - t0;
  int run_full = 0;
  primes = 0;
  for (u64 i = 0; i < n; i++) {
    if (res[i].cap || (i == 0 && res[i].col1 != 1)) return -1;
    primes += res[i].primes;
    if (i + 1 < n) run_full = std::max(run_full, res[i].full);
  }
  return std::max(run_full, res[n - 1].trunc) + 1;
}

static int cmd_selftest(const Opts& O) {
  int fails = 0;
  auto report = [&](bool ok, const std::string& what) {
    printf("  [%s] %s\n", ok ? " ok " : "FAIL", what.c_str());
    if (!ok) fails++;
    fflush(stdout);
  };

  printf("1. Chunked depth vs brute force on small ranges\n");
  {
    auto pr = small_primes(400000);
    Params P;
    P.K = 160;
    P.B = 512;
    for (u64 X : {1000ULL, 2000ULL, 5000ULL, 10000ULL, 30000ULL, 60000ULL, 100000ULL, 210000ULL, 400000ULL}) {
      size_t N = std::upper_bound(pr.begin(), pr.end(), X - 1) - pr.begin();
      int gb = brute_G(pr, N);
      for (u64 parts : {1ULL, 2ULL, 5ULL}) {
        if (X % parts) continue;
        u64 W = X / parts;
        if (parts > 1 && W < 2000) continue;
        for (int skip = 0; skip <= 1; skip++) {
          P.skip = skip;
          u64 cnt;
          double sec;
          int gf = fast_G(X, W, P, cnt, sec);
          report(gf == gb && cnt == N, "X=" + std::to_string(X) + " chunks=" + std::to_string(parts) +
                                           (skip ? " skip" : " no-skip") + ": G=" + std::to_string(gf) +
                                           " brute=" + std::to_string(gb));
        }
      }
    }
  }

  printf("2. Per-chunk results vs brute force at large heights\n");
  {
    Params P;
    P.K = 1280;
    P.B = 4096;
    for (u64 s : {1000000000000ULL, 123456789000000ULL, 1000000000000000ULL, 31415926535897932ULL,
                  100000000000000000ULL}) {
      u64 W = 20000000;  // 2e7
      int bf, bt;
      u64 bc;
      brute_chunk(s, s + W, P.K, bf, bt, bc);
      for (int skip = 0; skip <= 1; skip++) {
        for (int B : {1281, 4096, 8192}) {
          P.skip = skip;
          P.B = B;
          ChunkRunner r(P);
          ChunkResult R = r.run(s, s + W, nullptr);
          report(R.full == bf && R.trunc == bt && R.primes == bc,
                 "chunk at " + sci(s) + " B=" + std::to_string(B) + (skip ? " skip" : " no-skip") +
                     ": full=" + std::to_string(R.full) + " trunc=" + std::to_string(R.trunc) +
                     " (brute " + std::to_string(bf) + "/" + std::to_string(bt) + ")");
        }
      }
    }
  }

  printf("3. Published depths G(pi(10^n)) (OEIS A393110) and prime counts\n");
  {
    Params P;
    P.K = 512;
    P.B = 8192;
    for (int n = 3; n <= 10; n++) {
      u64 X = 1;
      for (int i = 0; i < n; i++) X *= 10;
      u64 W = X >= 100000000ULL ? X / 20 : X;
      u64 cnt;
      double sec;
      int G = fast_G(X, W, P, cnt, sec);
      report(G == G_POW10[n] && cnt == PI_POW10[n],
             "10^" + std::to_string(n) + ": G=" + std::to_string(G) + " (OEIS " + std::to_string(G_POW10[n]) +
                 "), pi=" + commas(cnt) + " (" + std::to_string(sec).substr(0, 5) + " s)");
    }
  }

#ifdef GILBREATH_GPU
  if (O.P.gpu) {
    printf("4. GPU-assisted chunks vs CPU-only chunks (every field must match)\n");
    Params G = O.P;
    G.gpuBatch = (i64)1 << 22;  // small batches: many batch boundaries, GPU and CPU both used
    if (!gpu_setup(G)) return 1;
    struct Case { u64 s, w; };
    for (Case c : {Case{0, 2000000000ULL}, Case{1000000000000ULL, 2000000000ULL},
                   Case{1000000000000000ULL, 3000000000ULL}, Case{10000000000000000ULL, 3000000000ULL},
                   Case{15000000000000000ULL, 2000000000ULL}}) {
      Params Pc = O.P;
      Pc.gpu = false;
      ChunkRunner cpu(Pc);
      AnyRunner hyb(G);
      ChunkResult a = cpu.run(c.s, c.s + c.w, nullptr);
      ChunkResult b = hyb.run(c.s, c.s + c.w, nullptr);
      bool ok = a.primes == b.primes && a.full == b.full && a.trunc == b.trunc && a.col1 == b.col1 &&
                a.first == b.first && a.last == b.last && a.cap == b.cap;
      char buf[256];
      snprintf(buf, sizeof buf, "chunk [%s, +%s): primes %llu/%llu full %d/%d trunc %d/%d col1 %d/%d | GPU batches %llu, CPU batches %llu",
               sci(c.s).c_str(), sci(c.w).c_str(), (unsigned long long)a.primes, (unsigned long long)b.primes, a.full, b.full,
               a.trunc, b.trunc, a.col1, b.col1, (unsigned long long)hyb.gpuBatches(), (unsigned long long)hyb.cpuBatches());
      report(ok, buf);
    }
  }
#else
  if (O.P.gpu) printf("4. (skipped: this build has no GPU support; use make gpu)\n");
#endif
  printf("\n%s\n", fails ? "SOME TESTS FAILED - do not start a run." : "All tests passed.");
  return fails ? 1 : 0;
}

// ---------------------------------------------------------------- merge
// Combines logs, e.g. from machines that each ran one --shard, or a cloud log and a home log.
// A chunk present in several logs must give the same result in each (primes, full, trunc,
// first column); any disagreement is reported and the merged log is not written.
static int cmd_merge(const Opts& O) {
  if (O.inputs.size() < 1 || O.out.empty()) {
    fprintf(stderr, "Usage: ./gilbreath merge A.log B.log ... --out ALL.log\n");
    return 1;
  }
  for (auto& in : O.inputs)
    if (in == O.out) { fprintf(stderr, "--out must be a new file, not one of the inputs.\n"); return 1; }
  if (file_exists(O.out)) { fprintf(stderr, "%s already exists; choose a new name.\n", O.out.c_str()); return 1; }
  u64 W = 0, target = 0;
  std::map<u64, Entry> good, capped;
  std::map<u64, std::string> from;
  u64 overlaps = 0, conflicts = 0;
  for (auto& in : O.inputs) {
    Log L;
    if (!read_log(in, L, true)) return 1;
    if (L.width == 0) { fprintf(stderr, "%s has no header line.\n", in.c_str()); return 1; }
    if (W && L.width != W) {
      fprintf(stderr, "%s uses chunk width %s but the others use %s; they cannot be merged.\n", in.c_str(),
              sci(L.width).c_str(), sci(W).c_str());
      return 1;
    }
    W = L.width;
    target = std::max(target, L.target);
    printf("%-28s %s chunks%s\n", in.c_str(), commas(L.good.size()).c_str(),
           L.bad_lines ? (" (" + std::to_string(L.bad_lines) + " incomplete line(s) ignored)").c_str() : "");
    for (auto& kv : L.good) {
      auto it = good.find(kv.first);
      if (it == good.end()) { good[kv.first] = kv.second; from[kv.first] = in; continue; }
      overlaps++;
      const Entry &a = it->second, &b = kv.second;
      if (a.primes != b.primes || a.full != b.full || a.trunc != b.trunc || a.col1 != b.col1 ||
          a.first != b.first || a.last != b.last) {
        conflicts++;
        if (conflicts <= 20)
          printf("  DISAGREE chunk %llu: %s says primes=%llu full=%d trunc=%d, %s says primes=%llu full=%d "
                 "trunc=%d\n",
                 (unsigned long long)kv.first, from[kv.first].c_str(), (unsigned long long)a.primes, a.full,
                 a.trunc, in.c_str(), (unsigned long long)b.primes, b.full, b.trunc);
      }
    }
    for (auto& kv : L.capped)
      if (!good.count(kv.first)) capped[kv.first] = kv.second;
  }
  for (auto& kv : good) capped.erase(kv.first);
  printf("\nChunks in more than one log: %s, all agreeing: %s\n", commas(overlaps).c_str(),
         conflicts ? "NO" : "yes");
  if (conflicts) {
    printf("%s chunk(s) disagree. Nothing written: rerun those chunks (e.g. with --no-skip) to find out "
           "which result is right.\n", commas(conflicts).c_str());
    return 2;
  }
  FILE* f = fopen(O.out.c_str(), "w");
  if (!f) { perror("merge"); return 1; }
  fprintf(f, "# gilbreath-log v1 width=%llu created=%s merged-from=%zu-logs\n", (unsigned long long)W,
          now_iso().c_str(), O.inputs.size());
  if (target) fprintf(f, "# target=%llu set=%s\n", (unsigned long long)target, now_iso().c_str());
  for (auto& kv : good) fputs(format_entry(kv.second).c_str(), f);
  for (auto& kv : capped) fputs(format_entry(kv.second).c_str(), f);
  fclose(f);
  printf("Wrote %s (%s chunks). See the combined result with:\n   ./gilbreath status --log %s\n",
         O.out.c_str(), commas(good.size()).c_str(), O.out.c_str());
  return 0;
}

// ---------------------------------------------------------------- main
int main(int argc, char** argv) {
  setvbuf(stdout, nullptr, _IOLBF, 0);
  if (argc < 2) { usage(); return 0; }
  std::string cmd = argv[1];
  Opts O;
  if (cmd == "help" || cmd == "--help" || cmd == "-h") { usage(); return 0; }
  if (!parse_opts(argc, argv, 2, O)) return 1;
  if (cmd != "merge" && !O.inputs.empty()) {
    fprintf(stderr, "Unexpected argument '%s' (try ./gilbreath help)\n", O.inputs[0].c_str());
    return 1;
  }
  if (cmd == "run") return cmd_run(O);
  if (cmd == "status") return cmd_status(O);
  if (cmd == "stop") return cmd_stop(O);
  if (cmd == "bench") return cmd_bench(O);
  if (cmd == "selftest") return cmd_selftest(O);
  if (cmd == "merge") return cmd_merge(O);
  fprintf(stderr, "Unknown command '%s' (try ./gilbreath help)\n", cmd.c_str());
  return 1;
}
