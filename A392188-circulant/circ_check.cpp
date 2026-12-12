// circ_check.cpp - independent cross-check of the determinant results of circ.cpp.
//
// Written separately and kept deliberately simple; it shares no code with circ.cpp:
//   - rows are permutations of 1..n with the value n in position 0 (circ.cpp uses 0..n-1 with 0 first);
//   - the multiplier symmetry is applied by explicitly building every image a'_k = a_(u*k mod n),
//     u a unit, and keeping only the lexicographically smallest row of each orbit;
//   - every determinant is computed by plain Gaussian elimination modulo four primes below 2^31 and
//     reconstructed exactly by the Chinese remainder theorem (Garner). No floating point, no
//     eigenvalues, no screening: every matrix is evaluated exactly.
//   - both families are computed directly: C(a) with entries 1..n and C(a-1) with entries 0..n-1.
// The only fact used without being re-derived here is that a cyclic shift of the first row moves the
// columns of the matrix cyclically, which multiplies the determinant by (-1)^(n-1).
//
//   ./circ_check N [--threads T]      prints max det, min det, min |det| > 0 and singularity for both families,
//                                     and appends a "check n=..." line to results.txt
//
// Build: g++ -O3 -std=c++17 -march=native -pthread -o circ_check circ_check.cpp   (-mcpu=native on ARM)
#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

typedef __int128 i128;
static const int MAXN = 17;
static const uint64_t P[4] = {2147483647ull, 2147483629ull, 2147483587ull, 2147483579ull};  // primes < 2^31
static int n;
static std::vector<int> units;

static uint64_t inv_mod(uint64_t a, uint64_t p) {  // extended Euclid
  int64_t t = 0, nt = 1, r = (int64_t)p, nr = (int64_t)a;
  while (nr) { int64_t q = r / nr, tmp = t - q * nt; t = nt; nt = tmp; tmp = r - q * nr; r = nr; nr = tmp; }
  return (uint64_t)(t < 0 ? t + (int64_t)p : t);
}
static uint64_t det_mod(const int* row, int add, uint64_t p) {
  uint64_t A[MAXN][MAXN];
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) A[i][j] = (uint64_t)(row[((j - i) % n + n) % n] + add) % p;
  uint64_t d = 1;
  for (int k = 0; k < n; k++) {
    int piv = k;
    while (piv < n && A[piv][k] == 0) piv++;
    if (piv == n) return 0;
    if (piv != k) { for (int j = 0; j < n; j++) std::swap(A[k][j], A[piv][j]); d = (p - d) % p; }
    d = d * A[k][k] % p;
    uint64_t inv = inv_mod(A[k][k], p);
    for (int i = k + 1; i < n; i++) {
      if (!A[i][k]) continue;
      uint64_t f = A[i][k] * inv % p;
      for (int j = k; j < n; j++) A[i][j] = (A[i][j] + (p - f) * A[k][j]) % p;
    }
  }
  return d;
}
// exact determinant from residues modulo the four primes (|det| < (P0 P1 P2 P3)/2, about 2^123)
static i128 det_exact(const int* row, int add) {
  uint64_t r[4];
  for (int i = 0; i < 4; i++) r[i] = det_mod(row, add, P[i]);
  // Garner: x = c0 + c1 P0 + c2 P0 P1 + c3 P0 P1 P2
  uint64_t c[4];
  for (int i = 0; i < 4; i++) {
    uint64_t v = r[i] % P[i];
    for (int j = 0; j < i; j++) {
      v = (v + P[i] - c[j] % P[i]) % P[i];
      v = v * inv_mod(P[j] % P[i], P[i]) % P[i];
    }
    c[i] = v;
  }
  unsigned __int128 x = 0, m = 1;
  for (int i = 0; i < 4; i++) { x += (unsigned __int128)c[i] * m; m *= P[i]; }
  if (x > m / 2) return -(i128)(m - x);
  return (i128)x;
}

static std::string str(i128 v) {
  if (v == 0) return "0";
  bool neg = v < 0; unsigned __int128 u = neg ? -(unsigned __int128)v : (unsigned __int128)v;
  std::string s; while (u) { s.insert(s.begin(), char('0' + (int)(u % 10))); u /= 10; }
  return neg ? "-" + s : s;
}

struct Stats {
  bool any = false, sing = false; i128 mx = 0, mn = 0, minpos = 0; std::vector<int> wmax, wmin;
  void add(i128 d, const int* row, int add) {
    // the shifted rows of this orbit have determinant d * (-1)^((n-1)s): include -d when n is even
    i128 vals[2] = {d, (n % 2 == 0) ? -d : d};
    for (i128 v : vals) {
      if (!any || v > mx) { mx = v; wmax.assign(row, row + n); for (int& x : wmax) x += add; }
      if (!any || v < mn) { mn = v; wmin.assign(row, row + n); for (int& x : wmin) x += add; }
      any = true;
    }
    if (d == 0) sing = true;
    else { i128 a = d < 0 ? -d : d; if (minpos == 0 || a < minpos) minpos = a; }
  }
  void merge(const Stats& o) {
    if (!o.any) return;
    if (!any || o.mx > mx) { mx = o.mx; wmax = o.wmax; }
    if (!any || o.mn < mn) { mn = o.mn; wmin = o.wmin; }
    if (o.minpos && (!minpos || o.minpos < minpos)) minpos = o.minpos;
    sing = sing || o.sing; any = true;
  }
};

static bool canonical(const int* a) {  // a is the lexicographically smallest image under k -> u k
  for (int u : units) {
    if (u == 1) continue;
    for (int k = 1; k < n; k++) {
      int b = a[(u * k) % n];
      if (b < a[k]) return false;
      if (b > a[k]) break;
    }
  }
  return true;
}

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s N [--threads T]\n", argv[0]); return 1; }
  n = atoi(argv[1]);
  int threads = (int)std::thread::hardware_concurrency();
  for (int i = 2; i + 1 < argc; i++) if (std::string(argv[i]) == "--threads") threads = atoi(argv[i + 1]);
  if (n < 3 || n > 16) { fprintf(stderr, "N must be 3..16\n"); return 1; }
  for (int u = 1; u < n; u++) { int a = u, b = n; while (b) { int t = a % b; a = b; b = t; } if (a == 1) units.push_back(u); }
  // tasks: (a1, a2)
  std::vector<std::pair<int, int>> tasks;
  for (int x = 1; x < n; x++) for (int y = 1; y < n; y++) if (x != y) tasks.push_back({x, y});
  std::atomic<size_t> next(0);
  std::atomic<long> classes(0);
  std::vector<Stats> s1(threads), s0(threads);
  std::mutex mu;
  auto work = [&](int t) {
    for (;;) {
      size_t i = next++;
      if (i >= tasks.size()) break;
      int a[MAXN]; a[0] = n; a[1] = tasks[i].first; a[2] = tasks[i].second;
      std::vector<int> rest;
      for (int v = 1; v < n; v++) if (v != a[1] && v != a[2]) rest.push_back(v);
      long cnt = 0;
      do {
        for (int k = 3; k < n; k++) a[k] = rest[k - 3];
        if (!canonical(a)) continue;
        cnt++;
        s1[t].add(det_exact(a, 0), a, 0);    // entries 1..n
        s0[t].add(det_exact(a, -1), a, -1);  // entries 0..n-1
      } while (std::next_permutation(rest.begin(), rest.end()));
      classes += cnt;
      if (i % 20 == 0) { std::lock_guard<std::mutex> g(mu); fprintf(stderr, "  %zu/%zu tasks\r", i, tasks.size()); }
    }
  };
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; t++) pool.emplace_back(work, t);
  for (auto& th : pool) th.join();
  Stats g1, g0;
  for (int t = 0; t < threads; t++) { g1.merge(s1[t]); g0.merge(s0[t]); }
  auto row = [](const std::vector<int>& w) { std::string s; for (size_t i = 0; i < w.size(); i++) s += (i ? "," : "") + std::to_string(w[i]); return s; };
  printf("check n=%d classes=%ld\n", n, classes.load());
  printf("  rows 1..n:   max det %s (first row %s)  min det %s  min |det|>0 %s  singular %s\n", str(g1.mx).c_str(),
         row(g1.wmax).c_str(), str(g1.mn).c_str(), str(g1.minpos).c_str(), g1.sing ? "yes" : "no");
  printf("  rows 0..n-1: max det %s  min det %s  min |det|>0 %s  singular %s\n", str(g0.mx).c_str(), str(g0.mn).c_str(),
         str(g0.minpos).c_str(), g0.sing ? "yes" : "no");
  FILE* f = fopen("results.txt", "a");  // verify.py skips "check" lines
  if (f) {
    fprintf(f, "check n=%d A328030=%s A392187=%s A309257=%s A392190=%s A392191=%s A392338=%s classes=%ld\n", n,
            str(g1.mx).c_str(), str(g1.mn).c_str(), str(g1.minpos).c_str(), str(g0.mx).c_str(), str(g0.mn).c_str(),
            str(g0.minpos).c_str(), classes.load());
    fclose(f);
  }
  return 0;
}
