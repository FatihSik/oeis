// circ.cpp - extremal determinants and permanents of n x n circulant matrices whose first row is a
// permutation of 0..n-1 or of 1..n.
//
//   determinant, rows from 1..n :  A328030 max, A392187 min, A309257 min positive |det|
//   determinant, rows from 0..n-1:  A392190 max, A392191 min, A392338 min positive |det|
//   permanent,   rows from 1..n :  A392188 max, A392189 min
//   permanent,   rows from 0..n-1:  A392192 max, A392193 min
//
// Notation: first row a_0..a_(n-1) (a permutation of 0..n-1), C(a)[i][j] = a_((j-i) mod n),
// f(x) = sum a_k x^k, w = exp(2 pi i/n).
//
// 1. Symmetry. For s in Z_n and u a unit mod n, the row a'_k = a_(u*k+s) gives a matrix with the same
//    permanent and determinant +-det: the multiplier u permutes rows and columns together, and the
//    shift s permutes columns cyclically (sign (-1)^((n-1)s)). The n*phi(n) maps act freely, so every
//    orbit has exactly one member with a_0 = 0 and a_1 < a_p for every unit p > 1. Only these
//    (n-1)!/phi(n) representatives are evaluated.
//
// 2. Determinants. det C(a) = f(1) * R(a) with R = prod_{j=1..n-1} f(w^j). Adding 1 to every entry
//    changes only the eigenvalue f(1) (from n(n-1)/2 to n(n+1)/2) and leaves R alone, so one search
//    over R serves both families:  det(rows 1..n) = det(rows 0..n-1) * (n+1)/(n-1).
//    For odd n, R = prod_{j=1..(n-1)/2} |f(w^j)|^2 >= 0. For even n, R = f(-1) * prod |f(w^j)|^2 and a
//    shift by one flips its sign, so min det = -max det.
//    The search evaluates the |f(w^j)| in double precision, incrementally along the depth-first search,
//    and keeps rigorous lower/upper bounds for |R| (error per factor <= EPS, far above the true rounding
//    error). Only matrices whose bounds could beat the best value found so far are evaluated exactly:
//    R mod two 63-bit primes p = 1 (mod n) (where w is an integer), combined by CRT. Singular matrices
//    are recognised exactly: f(-1) = 0, or Phi_d divides f mod (x^d - 1).
//
// 3. Permanents. Ryser: perm = (-1)^n sum_S (-1)^|S| prod_i r_i(S), r_i(S) = sum_{j in S} C[i][j].
//    Rotating S rotates the r_i, so only S containing column 0 are needed, each weighted n/|S|.
//    The 16 row sums sit in one 16-byte vector (each <= n(n+1)/2 <= 136 for n <= 16): a Gray-code step
//    is one vector add, and the product of the 16 bytes is taken exactly by widening multiplies
//    (8 x 16-bit, 4 x 32-bit, 2 x 64-bit, then one 64x64->128-bit product).
//
// Commands:
//   ./circ selftest                       check against all published terms (n <= 11 perm, n <= 13 det)
//                                         plus brute-force cross-checks of the fast routines
//   ./circ det N  [--log F] [--threads T] exhaustive determinant search, resumable
//   ./circ perm N [--log F] [--threads T] exhaustive permanent search, resumable
//   ./circ status det|perm N [--log F]    progress and best values so far
//
// Build: g++ -O3 -std=c++17 -march=native -pthread -o circ circ.cpp   (-mcpu=native on ARM)
#include "tasklog.hpp"
#include <cmath>

using tl::str;

static const int MAXN = 19;
static int N;
static bool isUnit[MAXN + 1];

static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }
static int phi(int n) { int c = 0; for (int k = 1; k <= n; k++) if (gcd(k, n) == 1) c++; return c; }
static long double factl(int n) { long double f = 1; for (int i = 2; i <= n; i++) f *= i; return f; }

// ---------------------------------------------------------------- task prefixes
// a task fixes a_1..a_L (L = min(4, n-1), 5 for n >= 19); a_0 = 0 always
static std::vector<std::vector<int>> make_tasks(int n) {
  int L = std::min(n >= 19 ? 5 : 4, n - 1);
  std::vector<std::vector<int>> out;
  std::vector<int> cur;
  std::vector<bool> used(n, false);
  used[0] = true;
  std::function<void(int)> go = [&](int p) {
    if (p > L) { out.push_back(cur); return; }
    for (int v = 1; v < n; v++) {
      if (used[v]) continue;
      if (p > 1 && isUnit[p] && v < cur[0]) continue;
      used[v] = true; cur.push_back(v); go(p + 1); cur.pop_back(); used[v] = false;
    }
  };
  go(1);
  return out;
}
static void setup(int n) {
  N = n;
  for (int p = 0; p <= MAXN; p++) isUnit[p] = (p > 0 && p < n && gcd(p, n) == 1);
}

// ---------------------------------------------------------------- modular arithmetic
static uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) { return (uint64_t)((u128)a * b % m); }
static uint64_t powmod(uint64_t a, uint64_t e, uint64_t m) {
  uint64_t r = 1 % m; a %= m;
  while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; }
  return r;
}
static bool is_prime(uint64_t n) {
  if (n < 2) return false;
  for (uint64_t p : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) { if (n % p == 0) return n == p; }
  uint64_t d = n - 1; int s = 0;
  while ((d & 1) == 0) { d >>= 1; s++; }
  for (uint64_t a : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
    uint64_t x = powmod(a, d, n);
    if (x == 1 || x == n - 1) continue;
    bool comp = true;
    for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { comp = false; break; } }
    if (comp) return false;
  }
  return true;
}
struct Prime { uint64_t p, w; uint64_t pw[MAXN]; };
static Prime PR[2];
static u128 MODM;  // PR[0].p * PR[1].p
static uint64_t INV01;  // p0^-1 mod p1

static void setup_primes(int n) {
  uint64_t k = ((((uint64_t)1) << 63) - 1) / n;
  for (int i = 0; i < 2; i++) {
    for (;; k--) {
      uint64_t p = k * n + 1;
      if (!is_prime(p)) continue;
      // primitive n-th root of unity
      uint64_t w = 0;
      for (uint64_t g = 2; g < 1000 && !w; g++) {
        uint64_t c = powmod(g, (p - 1) / n, p);
        bool prim = true;
        for (int q = 2; q <= n; q++) if (n % q == 0 && is_prime(q) && powmod(c, n / q, p) == 1) prim = false;
        if (prim) w = c;
      }
      if (!w) continue;
      PR[i].p = p; PR[i].w = w;
      for (int t = 0; t < n; t++) PR[i].pw[t] = powmod(w, t, p);
      k--;
      break;
    }
  }
  MODM = (u128)PR[0].p * PR[1].p;
  INV01 = powmod(PR[0].p % PR[1].p, PR[1].p - 2, PR[1].p);
}
// exact R = prod_{j=1..n-1} f(w^j), valid while |R| < MODM/2 (checked at start-up)
static i128 exact_R(const int* a) {
  uint64_t r[2];
  for (int i = 0; i < 2; i++) {
    const Prime& P = PR[i];
    uint64_t acc = 1;
    for (int j = 1; j < N; j++) {
      uint64_t s = (uint64_t)a[0] % P.p;
      for (int k = 1; k < N; k++) s = (s + mulmod((uint64_t)a[k], P.pw[(j * k) % N], P.p)) % P.p;
      acc = mulmod(acc, s, P.p);
    }
    r[i] = acc;
  }
  uint64_t p0 = PR[0].p, p1 = PR[1].p;
  uint64_t d = (r[1] + p1 - r[0] % p1) % p1;
  uint64_t t = mulmod(d, INV01, p1);
  u128 x = (u128)r[0] + (u128)p0 * t;  // 0 <= x < p0*p1
  if (x > MODM / 2) return -(i128)(MODM - x);
  return (i128)x;
}

// ---------------------------------------------------------------- cyclotomic test for singularity
static std::vector<long> CYC[MAXN + 1];  // coefficients of Phi_d, low degree first
static void setup_cyclotomic(int n) {
  for (int d = 1; d <= n; d++) {
    if (n % d) continue;
    std::vector<long> num(d + 1, 0);  // x^d - 1
    num[0] = -1; num[d] = 1;
    for (int e = 1; e < d; e++) {
      if (d % e) continue;
      const std::vector<long>& den = CYC[e];  // exact division by a monic polynomial
      int dn = (int)num.size() - 1, de = (int)den.size() - 1;
      std::vector<long> q(dn - de + 1, 0);
      for (int i = dn; i >= de; i--) {
        long c = num[i];
        q[i - de] = c;
        for (int j = 0; j <= de; j++) num[i - de + j] -= c * den[j];
      }
      num = q;
    }
    CYC[d] = num;
  }
}
// does Phi_d divide f(x) mod (x^d - 1)?  (i.e. f(zeta_d) == 0)
static bool phi_divides(const int* a, int d) {
  std::vector<long> b(d, 0);
  for (int k = 0; k < N; k++) b[k % d] += a[k];
  const std::vector<long>& c = CYC[d];
  int dc = (int)c.size() - 1;
  for (int i = d - 1; i >= dc; i--) {
    long t = b[i];
    if (t) for (int j = 0; j <= dc; j++) b[i - dc + j] -= t * c[j];
  }
  for (int i = 0; i < dc; i++) if (b[i]) return false;
  return true;
}

// ---------------------------------------------------------------- results
struct DetRes {
  static constexpr size_t KEEP = 64;   // at most this many maximising classes are listed (all are counted)
  i128 maxR; std::vector<int> wmax;    // R with the largest |R| (first class found)
  long nmax; std::vector<std::vector<int>> wall;  // number of classes attaining max |R|, and their rows
  i128 minpos; std::vector<int> wmin;  // smallest |R| > 0 (0 = none yet)
  int sing; std::vector<int> wsing;    // a singular matrix exists
  long cnt;
  void init() { maxR = 0; minpos = 0; sing = 0; cnt = 0; nmax = 0; wmax.clear(); wmin.clear(); wsing.clear(); wall.clear(); }
  void add_tie(const std::vector<std::vector<int>>& w, long k) {
    nmax += k;
    for (const auto& x : w) if (wall.size() < KEEP) wall.push_back(x);
  }
  std::string wall_str() const {
    if (wall.empty()) return "-";
    std::string s;
    for (size_t i = 0; i < wall.size(); i++) s += (i ? ";" : "") + tl::join(wall[i]);
    return s;
  }
  static i128 ab(i128 x) { return x < 0 ? -x : x; }
  void merge(const DetRes& o) {
    if (!o.wmax.empty()) {
      if (wmax.empty() || ab(o.maxR) > ab(maxR)) { maxR = o.maxR; wmax = o.wmax; nmax = o.nmax; wall = o.wall; }
      else if (ab(o.maxR) == ab(maxR)) add_tie(o.wall, o.nmax);
    }
    if (o.minpos > 0 && (minpos == 0 || o.minpos < minpos)) { minpos = o.minpos; wmin = o.wmin; }
    if (o.sing && !sing) { sing = 1; wsing = o.wsing; }
    cnt += o.cnt;
  }
  std::string fields() const {
    return "maxR=" + str(maxR) + " wmax=" + (wmax.empty() ? "-" : tl::join(wmax)) + " minpos=" + str(minpos) +
           " wmin=" + (wmin.empty() ? "-" : tl::join(wmin)) + " sing=" + std::to_string(sing) +
           " wsing=" + (wsing.empty() ? "-" : tl::join(wsing)) + " nmax=" + std::to_string(nmax) + " wall=" + wall_str() +
           " cnt=" + std::to_string(cnt);
  }
  bool parse(const std::string& l) {
    for (const char* k : {"maxR", "wmax", "minpos", "wmin", "sing", "wsing", "nmax", "wall", "cnt"})
      if (tl::field(l, k).empty()) return false;
    maxR = tl::parse_i128(tl::field(l, "maxR"));
    minpos = tl::parse_i128(tl::field(l, "minpos"));
    sing = atoi(tl::field(l, "sing").c_str());
    cnt = atol(tl::field(l, "cnt").c_str());
    auto w = [&](const char* k) { std::string s = tl::field(l, k); return s == "-" ? std::vector<int>() : tl::split_ints(s); };
    wmax = w("wmax"); wmin = w("wmin"); wsing = w("wsing");
    nmax = atol(tl::field(l, "nmax").c_str());
    wall.clear();
    std::string a = tl::field(l, "wall");
    if (a != "-") { size_t p = 0; while (p <= a.size()) { size_t q = a.find(';', p); if (q == std::string::npos) q = a.size(); wall.push_back(tl::split_ints(a.substr(p, q - p))); p = q + 1; } }
    return true;
  }
};

struct PermRes {
  i128 v[4]; std::vector<int> w[4];  // max1, min1 (rows 1..n), max0, min0 (rows 0..n-1)
  long cnt;
  void init() { for (int i = 0; i < 4; i++) { v[i] = 0; w[i].clear(); } cnt = 0; }
  void consider(int i, i128 x, const int* a) {
    bool better = w[i].empty() || ((i % 2 == 0) ? x > v[i] : x < v[i]);
    if (better) { v[i] = x; w[i].assign(a, a + N); }
  }
  void merge(const PermRes& o) {
    for (int i = 0; i < 4; i++)
      if (!o.w[i].empty() && (w[i].empty() || ((i % 2 == 0) ? o.v[i] > v[i] : o.v[i] < v[i]))) { v[i] = o.v[i]; w[i] = o.w[i]; }
    cnt += o.cnt;
  }
  std::string fields() const {
    static const char* K[4] = {"pmax1", "pmin1", "pmax0", "pmin0"};
    std::string s;
    for (int i = 0; i < 4; i++) s += std::string(K[i]) + "=" + str(v[i]) + " w" + K[i] + "=" + (w[i].empty() ? "-" : tl::join(w[i])) + " ";
    return s + "cnt=" + std::to_string(cnt);
  }
  bool parse(const std::string& l) {
    static const char* K[4] = {"pmax1", "pmin1", "pmax0", "pmin0"};
    for (int i = 0; i < 4; i++) {
      std::string a = tl::field(l, K[i]), b = tl::field(l, std::string("w") + K[i]);
      if (a.empty() || b.empty()) return false;
      v[i] = tl::parse_i128(a); w[i] = b == "-" ? std::vector<int>() : tl::split_ints(b);
    }
    if (tl::field(l, "cnt").empty()) return false;
    cnt = atol(tl::field(l, "cnt").c_str());
    return true;
  }
};

// ---------------------------------------------------------------- determinant search
struct DetSearch {
  static constexpr double EPS = 1e-9;  // bound on the error of each computed f(w^j); true error < 1e-12
  int a[MAXN];
  bool used[MAXN];
  int J;                                // number of conjugate pairs j = 1..J
  double cw[MAXN], sw[MAXN];            // cos, sin of 2 pi t / n
  double re[MAXN + 1][MAXN], im[MAXN + 1][MAXN];  // partial sums of f(w^j) after positions 1..p
  long hs[MAXN + 1];                    // partial sums of f(-1)
  DetRes r;
  double bestMaxD, bestMinD;            // exact best values as doubles (for screening)
  DetSearch() {
    J = (N - 1) / 2;
    for (int t = 0; t < N; t++) { cw[t] = cos(2 * M_PI * t / N); sw[t] = sin(2 * M_PI * t / N); }
  }
  void leaf() {
    r.cnt++;
    const double* R_ = re[N - 1]; const double* I_ = im[N - 1];
    long h = (N % 2 == 0) ? hs[N - 1] : 1;
    if (h == 0) {  // f(-1) = 0: singular
      if (!r.sing) { r.sing = 1; r.wsing.assign(a, a + N); }
      return;
    }
    double plo = 1, phi_ = 1; bool tiny = false;
    for (int j = 1; j <= J; j++) {
      double m = sqrt(R_[j] * R_[j] + I_[j] * I_[j]);
      if (m <= EPS) tiny = true;
      double lo = m > EPS ? m - EPS : 0, hi = m + EPS;
      plo *= lo * lo; phi_ *= hi * hi;
    }
    double ah = (double)(h < 0 ? -h : h);
    double hiR = ah * phi_ * (1 + 1e-9), loR = ah * plo * (1 - 1e-9);
    if (tiny) {  // possibly singular: decide exactly
      for (int j = 1; j <= J; j++) {
        double m = sqrt(R_[j] * R_[j] + I_[j] * I_[j]);
        if (m <= EPS && phi_divides(a, N / gcd(j, N))) {
          if (!r.sing) { r.sing = 1; r.wsing.assign(a, a + N); }
          return;
        }
      }
    }
    bool candMax = r.wmax.empty() || hiR >= bestMaxD;
    bool candMin = r.minpos == 0 || tiny || loR <= bestMinD;
    if (!candMax && !candMin) return;
    i128 x = exact_R(a);
    i128 ax = x < 0 ? -x : x;
    if (ax == 0) { if (!r.sing) { r.sing = 1; r.wsing.assign(a, a + N); } return; }
    if (r.wmax.empty() || ax > DetRes::ab(r.maxR)) {
      r.maxR = x; r.wmax.assign(a, a + N); bestMaxD = (double)ax * (1 - 1e-9);
      r.nmax = 1; r.wall.assign(1, r.wmax);
    } else if (ax == DetRes::ab(r.maxR)) {
      r.nmax++; if (r.wall.size() < DetRes::KEEP) r.wall.emplace_back(a, a + N);
    }
    if (r.minpos == 0 || ax < r.minpos) { r.minpos = ax; r.wmin.assign(a, a + N); bestMinD = (double)ax * (1 + 1e-9); }
  }
  void place(int p, int v) {  // set a_p = v and update the partial sums from level p-1
    a[p] = v;
    for (int j = 1; j <= J; j++) {
      int t = (j * p) % N;
      re[p][j] = re[p - 1][j] + v * cw[t];
      im[p][j] = im[p - 1][j] + v * sw[t];
    }
    hs[p] = hs[p - 1] + ((p & 1) ? -v : v);
  }
  void rec(int p) {
    if (p == N) { leaf(); return; }
    for (int v = 1; v < N; v++) {
      if (used[v]) continue;
      if (p > 1 && isUnit[p] && v < a[1]) continue;
      used[v] = true; place(p, v); rec(p + 1); used[v] = false;
    }
  }
  DetRes run(const std::vector<int>& pre) {
    r.init(); bestMaxD = 0; bestMinD = 0;
    memset(used, 0, sizeof used);
    a[0] = 0; used[0] = true;
    for (int j = 0; j < MAXN; j++) { re[0][j] = 0; im[0][j] = 0; }
    hs[0] = 0;
    for (size_t i = 0; i < pre.size(); i++) { used[pre[i]] = true; place((int)i + 1, pre[i]); }
    rec((int)pre.size() + 1);
    return r;
  }
};

// ---------------------------------------------------------------- permanent search
typedef uint8_t u8x16 __attribute__((vector_size(16)));
typedef uint8_t u8x8 __attribute__((vector_size(8)));
typedef uint16_t u16x8 __attribute__((vector_size(16)));
typedef uint16_t u16x4 __attribute__((vector_size(8)));
typedef uint32_t u32x4 __attribute__((vector_size(16)));
typedef uint32_t u32x2 __attribute__((vector_size(8)));
typedef uint64_t u64x2 __attribute__((vector_size(16)));

// exact product of the 16 bytes of v (any byte values): 255^16 < 2^128. Lanes are multiplied in
// pairs with widening: 8 x 16-bit, 4 x 32-bit, 2 x 64-bit, then one 64 x 64 -> 128-bit product.
#if defined(__aarch64__)
#include <arm_neon.h>
static inline u128 prod16(u8x16 v) {
  uint8x16_t x; memcpy(&x, &v, 16);
  uint16x8_t a = vmull_u8(vget_low_u8(x), vget_high_u8(x));
  uint32x4_t b = vmull_u16(vget_low_u16(a), vget_high_u16(a));
  uint64x2_t c = vmull_u32(vget_low_u32(b), vget_high_u32(b));
  return (u128)vgetq_lane_u64(c, 0) * vgetq_lane_u64(c, 1);
}
#elif defined(__has_builtin) && __has_builtin(__builtin_shufflevector) && __has_builtin(__builtin_convertvector)
static inline u128 prod16(u8x16 v) {
  u8x8 lo = __builtin_shufflevector(v, v, 0, 1, 2, 3, 4, 5, 6, 7);
  u8x8 hi = __builtin_shufflevector(v, v, 8, 9, 10, 11, 12, 13, 14, 15);
  u16x8 p = __builtin_convertvector(lo, u16x8) * __builtin_convertvector(hi, u16x8);
  u16x4 plo = __builtin_shufflevector(p, p, 0, 1, 2, 3), phi_ = __builtin_shufflevector(p, p, 4, 5, 6, 7);
  u32x4 q = __builtin_convertvector(plo, u32x4) * __builtin_convertvector(phi_, u32x4);
  u32x2 qlo = __builtin_shufflevector(q, q, 0, 1), qhi = __builtin_shufflevector(q, q, 2, 3);
  u64x2 s = __builtin_convertvector(qlo, u64x2) * __builtin_convertvector(qhi, u64x2);
  return (u128)s[0] * s[1];
}
#else
static inline u128 prod16(u8x16 v) {
  uint16_t p[8]; uint32_t q[4]; uint64_t s[2];
  for (int i = 0; i < 8; i++) p[i] = (uint16_t)((uint16_t)v[i] * v[i + 8]);
  for (int i = 0; i < 4; i++) q[i] = (uint32_t)p[i] * p[i + 4];
  for (int i = 0; i < 2; i++) s[i] = (uint64_t)q[i] * q[i + 2];
  return (u128)s[0] * s[1];
}
#endif

// permanents of C(a) (rows 0..n-1) and C(a+1) (rows 1..n); needs n <= 16
static void perm_pair(const int* a, int n, i128& p0, i128& p1) {
  u8x16 rot0[16], rot1[16];
  for (int j = 0; j < n; j++) {
    u8x16 x0 = {0}, x1 = {0};
    for (int i = 0; i < n; i++) { x0[i] = (uint8_t)a[(j - i + n) % n]; x1[i] = (uint8_t)(a[(j - i + n) % n] + 1); }
    rot0[j] = x0; rot1[j] = x1;
  }
  u8x16 pad = {0};
  for (int i = n; i < 16; i++) pad[i] = 1;
  u8x16 s0 = rot0[0] + pad, s1 = rot1[0] + pad;
  u128 A0[17] = {0}, A1[17] = {0};
  int k = 1;
  A0[1] += prod16(s0); A1[1] += prod16(s1);
  unsigned inS = 1;  // bit j: column j in S (column 0 always)
  const unsigned lim = 1u << (n - 1);
  for (unsigned g = 1; g < lim; g++) {
    int col = __builtin_ctz(g) + 1;
    inS ^= 1u << col;
    if (inS >> col & 1) { s0 += rot0[col]; s1 += rot1[col]; k++; }
    else { s0 -= rot0[col]; s1 -= rot1[col]; k--; }
    A0[k] += prod16(s0); A1[k] += prod16(s1);
  }
  i128 t0 = 0, t1 = 0;
  for (int m = 1; m <= n; m++) {
    u128 x0 = (u128)n * A0[m], x1 = (u128)n * A1[m];
    if (x0 % m || x1 % m) { fprintf(stderr, "internal error: Ryser orbit sum not divisible\n"); abort(); }
    i128 b0 = (i128)(x0 / m), b1 = (i128)(x1 / m);
    if (m & 1) { t0 -= b0; t1 -= b1; } else { t0 += b0; t1 += b1; }
  }
  if (n & 1) { t0 = -t0; t1 = -t1; }
  p0 = t0; p1 = t1;
}

struct PermSearch {
  int a[MAXN]; bool used[MAXN];
  PermRes r;
  void leaf() {
    r.cnt++;
    i128 p0, p1;
    perm_pair(a, N, p0, p1);
    r.consider(0, p1, a); r.consider(1, p1, a); r.consider(2, p0, a); r.consider(3, p0, a);
  }
  void rec(int p) {
    if (p == N) { leaf(); return; }
    for (int v = 1; v < N; v++) {
      if (used[v]) continue;
      if (p > 1 && isUnit[p] && v < a[1]) continue;
      used[v] = true; a[p] = v; rec(p + 1); used[v] = false;
    }
  }
  PermRes run(const std::vector<int>& pre) {
    r.init(); memset(used, 0, sizeof used);
    a[0] = 0; used[0] = true;
    for (size_t i = 0; i < pre.size(); i++) { a[i + 1] = pre[i]; used[pre[i]] = true; }
    rec((int)pre.size() + 1);
    return r;
  }
};

// ---------------------------------------------------------------- reporting
// decimal string of x * m for small m >= 0 (handles values beyond 128 bits)
static std::string mul_small(i128 x, long m) {
  bool neg = x < 0; u128 u = neg ? -(u128)x : (u128)x;
  std::string s = str((i128)u);  // u < 2^127 here
  std::string out; long carry = 0;
  for (int i = (int)s.size() - 1; i >= 0; i--) { long d = (s[i] - '0') * m + carry; out.insert(out.begin(), char('0' + d % 10)); carry = d / 10; }
  while (carry) { out.insert(out.begin(), char('0' + carry % 10)); carry /= 10; }
  size_t z = 0; while (z + 1 < out.size() && out[z] == '0') z++;
  out = out.substr(z);
  return (neg && out != "0") ? "-" + out : out;
}

struct DetValues { std::string maxdet1, mindet1, minpos1, maxdet0, mindet0, minpos0; };
static DetValues det_values(const DetRes& g, int n) {
  long f0 = (long)n * (n - 1) / 2, f1 = (long)n * (n + 1) / 2;
  i128 M = DetRes::ab(g.maxR);
  DetValues d;
  d.maxdet1 = mul_small(M, f1); d.maxdet0 = mul_small(M, f0);
  if (n % 2 == 0) { d.mindet1 = mul_small(-M, f1); d.mindet0 = mul_small(-M, f0); }
  else if (g.sing) { d.mindet1 = "0"; d.mindet0 = "0"; }
  else { d.mindet1 = mul_small(g.minpos, f1); d.mindet0 = mul_small(g.minpos, f0); }
  d.minpos1 = g.minpos ? mul_small(g.minpos, f1) : "none";
  d.minpos0 = g.minpos ? mul_small(g.minpos, f0) : "none";
  return d;
}
static std::string row1(const std::vector<int>& w) { std::vector<int> v(w); for (int& x : v) x++; return tl::join(v); }
static void print_det(const DetRes& g, int n) {
  DetValues d = det_values(g, n);
  printf("  rows 1..n:   max det (A328030) %s   min det (A392187) %s   min |det|>0 (A309257) %s\n",
         d.maxdet1.c_str(), d.mindet1.c_str(), d.minpos1.c_str());
  printf("  rows 0..n-1: max det (A392190) %s   min det (A392191) %s   min |det|>0 (A392338) %s\n",
         d.maxdet0.c_str(), d.mindet0.c_str(), d.minpos0.c_str());
  printf("  R = det/f(1): max |R| %s at first row (0..n-1) %s; min |R|>0 %s at %s; singular %s%s\n",
         str(g.maxR).c_str(), tl::join(g.wmax).c_str(), str(g.minpos).c_str(), tl::join(g.wmin).c_str(),
         g.sing ? "yes, e.g. " : "no", g.sing ? tl::join(g.wsing).c_str() : "");
  printf("  classes evaluated: %ld\n", g.cnt);
}
static void print_perm(const PermRes& g) {
  printf("  rows 1..n:   max perm (A392188) %s at %s   min perm (A392189) %s at %s\n", str(g.v[0]).c_str(),
         row1(g.w[0]).c_str(), str(g.v[1]).c_str(), row1(g.w[1]).c_str());
  printf("  rows 0..n-1: max perm (A392192) %s at %s   min perm (A392193) %s at %s\n", str(g.v[2]).c_str(),
         tl::join(g.w[2]).c_str(), str(g.v[3]).c_str(), tl::join(g.w[3]).c_str());
  printf("  classes evaluated: %ld\n", g.cnt);
}

static long expected_classes(int n) { return (long)llroundl(factl(n - 1) / phi(n)); }

static bool det_range_ok(int n) {
  // Parseval: sum_{j=1}^{n-1} |f(w^j)|^2 = n*sum a_k^2 - f(1)^2 = n^2 (n^2-1)/12 for a row 0..n-1, so by AM-GM
  // |R| = prod |f(w^j)| <= (n^2 (n^2-1) / (12 (n-1)))^((n-1)/2); this must stay below MODM/2
  long double S = (long double)n * n * ((long double)n * n - 1) / 12;
  long double bound = powl(S / (n - 1), (n - 1) / 2.0L);
  return bound < (long double)MODM / 2.5L;
}

static DetRes det_all(int n, int threads) {
  setup(n); setup_primes(n); setup_cyclotomic(n);
  auto tasks = make_tasks(n);
  std::vector<DetRes> parts(threads);
  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; t++) pool.emplace_back([&, t]() {
    DetSearch S; parts[t].init();
    for (;;) { size_t i = next++; if (i >= tasks.size()) break; parts[t].merge(S.run(tasks[i])); }
  });
  for (auto& th : pool) th.join();
  DetRes g; g.init();
  for (auto& p : parts) g.merge(p);
  return g;
}
static PermRes perm_all(int n, int threads) {
  setup(n);
  auto tasks = make_tasks(n);
  std::vector<PermRes> parts(threads);
  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; t++) pool.emplace_back([&, t]() {
    PermSearch S; parts[t].init();
    for (;;) { size_t i = next++; if (i >= tasks.size()) break; parts[t].merge(S.run(tasks[i])); }
  });
  for (auto& th : pool) th.join();
  PermRes g; g.init();
  for (auto& p : parts) g.merge(p);
  return g;
}

// ---------------------------------------------------------------- self-test
// published terms (OEIS, Dec 2026); index = n
static const std::vector<std::string> K328030 = {"1", "1", "3", "18", "160", "2325", "41895", "961772", "26978400", "929587995", "36843728625", "1705290814194", "89802671542272", "5336424046419557", "354379732734283200", "26217887820341243400"};
static const std::vector<std::string> K392187 = {"1", "1", "-3", "18", "-160", "75", "-41895", "196", "-26978400", "0", "-36843728625", "726", "-89802671542272", "1183", "-354379732734283200"};
static const std::vector<std::string> K309257 = {"", "1", "3", "18", "80", "75", "3087", "196", "1440", "405", "6325", "726", "7488", "1183", "11025", "1800"};
static const std::vector<std::string> K392190 = {"1", "0", "1", "9", "96", "1550", "29925", "721329", "20983200", "743670396", "30144868875", "1421075678495", "75986875920384"};
static const std::vector<std::string> K392191 = {"1", "0", "-1", "9", "-96", "50", "-29925", "147", "-20983200", "0", "-30144868875", "605", "-75986875920384", "1014"};
static const std::vector<std::string> K392338 = {"", "", "1", "9", "48", "50", "2205", "147", "1120", "324", "5175", "605", "6336", "1014"};
static const std::vector<std::string> K392188 = {"1", "1", "5", "54", "1090", "33615", "1550076", "95989180", "7973023112", "828563312835", "108437962790400", "16996695656119410"};
static const std::vector<std::string> K392189 = {"1", "1", "5", "54", "1060", "33075", "1509468", "94606456", "7798208776", "817389953433", "106236170581477", "16767912191730722"};
static const std::vector<std::string> K392192 = {"1", "0", "1", "9", "194", "5370", "248892", "14510496", "1214627720", "122075319780", "16054620982400", "2466220453001965"};
static const std::vector<std::string> K392193 = {"1", "0", "1", "9", "164", "4930", "222468", "13846245", "1133788866", "118120672980", "15268514307713", "2398373104558453"};

static bool chk(const char* name, const std::vector<std::string>& K, int n, const std::string& got, bool& ok, std::string& msg) {
  if (n >= (int)K.size() || K[n].empty()) return true;
  bool m = K[n] == got;
  if (!m) { ok = false; msg += std::string(" ") + name + "(" + std::to_string(n) + ")=" + got + "!=" + K[n]; }
  return m;
}

// slow references
static i128 det_bareiss(const int* a, int n, int add) {
  i128 M[MAXN][MAXN];
  for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) M[i][j] = a[(j - i + n) % n] + add;
  int sign = 1; i128 prev = 1;
  for (int k = 0; k < n - 1; k++) {
    if (M[k][k] == 0) {
      int r = k + 1; while (r < n && M[r][k] == 0) r++;
      if (r == n) return 0;
      for (int j = 0; j < n; j++) std::swap(M[k][j], M[r][j]);
      sign = -sign;
    }
    for (int i = k + 1; i < n; i++) for (int j = k + 1; j < n; j++) M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) / prev;
    prev = M[k][k];
  }
  return sign * M[n - 1][n - 1];
}
static i128 perm_ryser(const int* a, int n, int add) {
  i128 total = 0;
  for (unsigned S = 1; S < (1u << n); S++) {
    i128 p = 1;
    for (int i = 0; i < n; i++) { i128 s = 0; for (int j = 0; j < n; j++) if (S >> j & 1) s += a[(j - i + n) % n] + add; p *= s; }
    total += (__builtin_popcount(S) & 1) ? -p : p;
  }
  return (n & 1) ? -total : total;
}

static int cmd_selftest(int threads) {
  bool ok = true;
  // 1. brute-force cross-checks of exact_R, singularity test and perm_pair on random rows
  srand(12345);
  for (int n = 2; n <= 12; n++) {
    setup(n); setup_primes(n); setup_cyclotomic(n);
    for (int trial = 0; trial < 300; trial++) {
      int a[MAXN]; for (int i = 0; i < n; i++) a[i] = i;
      for (int i = n - 1; i > 0; i--) std::swap(a[i], a[rand() % (i + 1)]);
      i128 d0 = det_bareiss(a, n, 0), d1 = det_bareiss(a, n, 1), R = exact_R(a);
      long f0 = (long)n * (n - 1) / 2, f1 = (long)n * (n + 1) / 2;
      bool good = (d0 == R * f0) && (d1 == R * f1);
      bool singular = (R == 0), found = false;
      for (int d = 2; d <= n; d++) if (n % d == 0 && phi_divides(a, d)) found = true;
      good = good && (singular == found);
      if (n <= 12) {
        i128 p0, p1; perm_pair(a, n, p0, p1);
        good = good && p0 == perm_ryser(a, n, 0) && p1 == perm_ryser(a, n, 1);
      }
      if (!good) { ok = false; printf("  [FAIL] cross-check n=%d\n", n); break; }
    }
  }
  printf("  [%s] exact det (CRT), singularity test and fast permanent agree with Bareiss/Ryser on random rows, n=2..12\n", ok ? " ok " : "FAIL");
  // 2. class counts and published terms
  for (int n = 2; n <= 13; n++) {
    DetRes g = det_all(n, threads);
    DetValues d = det_values(g, n);
    std::string msg; bool o = true;
    if (g.cnt != expected_classes(n)) { o = false; msg += " class count " + std::to_string(g.cnt); }
    chk("A328030", K328030, n, d.maxdet1, o, msg); chk("A392187", K392187, n, d.mindet1, o, msg);
    chk("A309257", K309257, n, d.minpos1, o, msg); chk("A392190", K392190, n, d.maxdet0, o, msg);
    chk("A392191", K392191, n, d.mindet0, o, msg); chk("A392338", K392338, n, d.minpos0, o, msg);
    printf("  [%s] det  n=%2d: %s %s %s | %s %s %s%s\n", o ? " ok " : "FAIL", n, d.maxdet1.c_str(), d.mindet1.c_str(),
           d.minpos1.c_str(), d.maxdet0.c_str(), d.mindet0.c_str(), d.minpos0.c_str(), msg.c_str());
    ok = ok && o;
  }
  for (int n = 2; n <= 11; n++) {
    PermRes g = perm_all(n, threads);
    std::string msg; bool o = true;
    if (g.cnt != expected_classes(n)) { o = false; msg += " class count " + std::to_string(g.cnt); }
    chk("A392188", K392188, n, str(g.v[0]), o, msg); chk("A392189", K392189, n, str(g.v[1]), o, msg);
    chk("A392192", K392192, n, str(g.v[2]), o, msg); chk("A392193", K392193, n, str(g.v[3]), o, msg);
    printf("  [%s] perm n=%2d: %s %s | %s %s%s\n", o ? " ok " : "FAIL", n, str(g.v[0]).c_str(), str(g.v[1]).c_str(),
           str(g.v[2]).c_str(), str(g.v[3]).c_str(), msg.c_str());
    ok = ok && o;
  }
  // 3. ties: every row with a_0 = 0 lies in exactly one class, and each class has phi(n) such rows, so the number
  //    of rows (brute force) attaining max |R| must equal phi(n) * (number of maximising classes counted)
  for (int n = 3; n <= 10; n++) {
    DetRes g = det_all(n, threads);  // also sets N and the primes for exact_R
    i128 M = DetRes::ab(g.maxR); long rows = 0;
    int a[MAXN]; for (int i = 0; i < n; i++) a[i] = i;
    do { i128 x = exact_R(a); if ((x < 0 ? -x : x) == M) rows++; } while (std::next_permutation(a + 1, a + n));
    bool o = rows == g.nmax * phi(n) && (long)g.wall.size() == std::min<long>(g.nmax, DetRes::KEEP);
    for (auto& w : g.wall) { i128 x = exact_R(w.data()); if ((x < 0 ? -x : x) != M) o = false; }
    printf("  [%s] ties n=%2d: %ld maximising classes, %ld maximising rows with a_0 = 0\n", o ? " ok " : "FAIL", n, g.nmax, rows);
    ok = ok && o;
  }
  printf(ok ? "All tests passed.\n" : "SELFTEST FAILED - do not use the results.\n");
  return ok ? 0 : 1;
}

// ---------------------------------------------------------------- commands
int main(int argc, char** argv) {
  if (argc < 2) {
    fprintf(stderr, "usage: %s selftest [--threads T] | det N | perm N | status det|perm N   [--log F] [--threads T]\n", argv[0]);
    return 1;
  }
  std::string cmd = argv[1];
  int threads = (int)std::thread::hardware_concurrency();
  std::string log;
  std::vector<std::string> pos;
  for (int i = 2; i < argc; i++) {
    std::string s = argv[i];
    if (s == "--threads" && i + 1 < argc) threads = atoi(argv[++i]);
    else if (s == "--log" && i + 1 < argc) log = argv[++i];
    else pos.push_back(s);
  }
  if (cmd == "selftest") return cmd_selftest(threads);
  std::string mode = cmd;
  if (cmd == "status") { if (pos.empty()) { fprintf(stderr, "status det|perm N\n"); return 1; } mode = pos[0]; pos.erase(pos.begin()); }
  if ((mode != "det" && mode != "perm") || pos.empty()) { fprintf(stderr, "unknown command\n"); return 1; }
  int n = atoi(pos[0].c_str());
  if (n < 3 || n > MAXN || (mode == "perm" && n > 16)) { fprintf(stderr, "n out of range (det: 3..%d, perm: 3..16)\n", MAXN); return 1; }
  if (log.empty()) log = "circ-" + mode + "-n" + std::to_string(n) + ".log";
  setup(n);
  auto tasks = make_tasks(n);
  if (mode == "det") {
    setup_primes(n); setup_cyclotomic(n);
    if (!det_range_ok(n)) { fprintf(stderr, "n too large for the 126-bit exact check\n"); return 1; }
    if (cmd == "status") { tl::print_status<DetRes>("det", n, (long)tasks.size(), log, [&](const DetRes& g) { print_det(g, n); }); return 0; }
    auto mk = [&]() -> std::function<DetRes(long)> {
      auto S = std::make_shared<DetSearch>();
      return [S, &tasks](long t) { return S->run(tasks[t]); };
    };
    if (!tl::run_tasks<DetRes>("det", n, (long)tasks.size(), log, threads, mk)) return 1;
    DetRes g = tl::combine(tl::read_log<DetRes>(log, "det", n));
    printf("RESULT det n=%d:\n", n); print_det(g, n);
    if (g.cnt != expected_classes(n)) { fprintf(stderr, "class count %ld != %ld\n", g.cnt, expected_classes(n)); return 1; }
    DetValues d = det_values(g, n);
    tl::append_result("results.txt", "det n=" + std::to_string(n) + " A328030=" + d.maxdet1 + " A392187=" + d.mindet1 +
                      " A309257=" + d.minpos1 + " A392190=" + d.maxdet0 + " A392191=" + d.mindet0 + " A392338=" +
                      d.minpos0 + " maxR=" + str(g.maxR) + " wmax=" + tl::join(g.wmax) + " minposR=" + str(g.minpos) +
                      " wmin=" + tl::join(g.wmin) + " singular=" + std::to_string(g.sing) + " wsing=" +
                      (g.sing ? tl::join(g.wsing) : "-") + " maxclasses=" + std::to_string(g.nmax) + " wmaxall=" +
                      g.wall_str() + " classes=" + std::to_string(g.cnt));
    return 0;
  } else {
    if (cmd == "status") { tl::print_status<PermRes>("perm", n, (long)tasks.size(), log, [&](const PermRes& g) { print_perm(g); }); return 0; }
    auto mk = [&]() -> std::function<PermRes(long)> {
      auto S = std::make_shared<PermSearch>();
      return [S, &tasks](long t) { return S->run(tasks[t]); };
    };
    if (!tl::run_tasks<PermRes>("perm", n, (long)tasks.size(), log, threads, mk)) return 1;
    PermRes g = tl::combine(tl::read_log<PermRes>(log, "perm", n));
    printf("RESULT perm n=%d:\n", n); print_perm(g);
    if (g.cnt != expected_classes(n)) { fprintf(stderr, "class count %ld != %ld\n", g.cnt, expected_classes(n)); return 1; }
    tl::append_result("results.txt", "perm n=" + std::to_string(n) + " A392188=" + str(g.v[0]) + " A392189=" + str(g.v[1]) +
                      " A392192=" + str(g.v[2]) + " A392193=" + str(g.v[3]) + " w188=" + row1(g.w[0]) + " w189=" +
                      row1(g.w[1]) + " w192=" + tl::join(g.w[2]) + " w193=" + tl::join(g.w[3]) +
                      " classes=" + std::to_string(g.cnt));
    return 0;
  }
}
