// klein.cpp - OEIS A399959: T(m,n) = number of perfect matchings (dimer coverings) of the m X 2n grid
// graph on the Klein bottle, m >= 2, n >= 1; the array is read by antidiagonals.
//
// Graph (as in the entry): vertices (r, c), rows r = 0..m-1, columns c = 0..2n-1.
//   vertical edges   (r, c) - (r+1 mod m, c)             (each column is a cycle C_m; for m = 2 the two
//                                                           edges between rows 0 and 1 are both kept)
//   horizontal edges (r, c) - (r, c+1),  c < 2n-1
//   twisted wrap     (r, 2n-1) - (m-1-r, 0)
//
// Transfer matrix along the columns. The state entering column c is the set S of rows whose vertex
// is matched by a horizontal edge from column c-1. Column c then sends a set t (disjoint from S) of
// horizontal edges on to column c+1, and the remaining rows of the column must be covered by
// vertical edges: the number of ways is the number of perfect matchings of the cycle C_m restricted
// to those rows. After 2n columns the outgoing set, reflected r -> m-1-r by the twist, must equal the
// incoming set S0 of column 0, so
//   T(m,n) = sum over S0 of (T^(2n))[S0][reflect(S0)].
// Each S0 is an independent run (parallel tasks). For each set R of free rows the possible t with a
// nonzero vertical-matching count are listed once (about 2.62^m entries in all), so one column step
// costs about 2.62^m multiply-adds. All arithmetic is exact in 128 bits with overflow checks.
//
// The conventions were checked against all 27 published terms (selftest).
//
//   ./klein selftest                                the 27 published terms
//   ./klein run D [--log F] [--threads T]           antidiagonal D (T(2,D), T(3,D-1), ..., T(D+1,1)), resumable
//   ./klein status D [--log F]
//   ./klein bfile D1 D2 [--log-prefix P]            b-file lines for antidiagonals 1..D2 from finished logs
//
// Build: g++ -O3 -std=c++17 -march=native -pthread -o klein klein.cpp   (-mcpu=native on ARM)
#include "tasklog.hpp"

using tl::str;
static const int MAXM = 22;

// number of perfect matchings of the cycle C_m (m >= 3) or of the doubled edge (m = 2) on vertex set `free`
static int cycle_matchings(int m, uint32_t free) {
  if (free == 0) return 1;
  if (m == 2) return free == 3 ? 2 : 0;
  uint32_t full = (1u << m) - 1;
  if (free == full) return (m % 2 == 0) ? 2 : 0;
  int start = 0;
  while (free >> start & 1) start++;  // a row that is not free
  int run = 0;
  for (int k = 1; k <= m; k++) {
    int r = (start + k) % m;
    if (free >> r & 1) run++;
    else { if (run % 2) return 0; run = 0; }
  }
  return 1;
}

// for every set R of rows not entered from the left: the (t, ways) with t subset of R and
// ways = matchings of R \ t > 0
struct Trans {
  int m;
  std::vector<uint32_t> start;  // offsets into lists, size 2^m + 1
  std::vector<uint32_t> tt;
  std::vector<uint8_t> ways;
  explicit Trans(int m_) : m(m_) {
    uint32_t full = (1u << m) - 1;
    std::vector<uint8_t> M(1u << m);
    for (uint32_t f = 0; f <= full; f++) M[f] = (uint8_t)cycle_matchings(m, f);
    start.resize((1u << m) + 1);
    for (uint32_t R = 0; R <= full; R++) {
      start[R] = (uint32_t)tt.size();
      uint32_t U = R;  // U = vertically matched rows, t = R \ U
      for (;;) {
        if (M[U]) { tt.push_back(R & ~U); ways.push_back(M[U]); }
        if (U == 0) break;
        U = (U - 1) & R;
      }
    }
    start[1u << m] = (uint32_t)tt.size();
  }
};

static uint32_t reflect(uint32_t s, int m) {
  uint32_t r = 0;
  for (int i = 0; i < m; i++) if (s >> i & 1) r |= 1u << (m - 1 - i);
  return r;
}

static void addmul(u128& acc, u128 v, unsigned w) {
  u128 p;
  if (__builtin_mul_overflow(v, (u128)w, &p) || __builtin_add_overflow(acc, p, &acc)) {
    fprintf(stderr, "128-bit overflow - the value is too large for this program\n");
    abort();
  }
}

// sum over S0 in [lo, hi) of (T^(2n))[S0][reflect(S0)]
static u128 partial(const Trans& T, int n, uint32_t lo, uint32_t hi) {
  int m = T.m;
  uint32_t full = (1u << m) - 1, NS = 1u << m;
  std::vector<u128> v(NS), w(NS);
  std::vector<uint32_t> act, act2;  // nonzero states
  u128 total = 0;
  for (uint32_t s0 = lo; s0 < hi; s0++) {
    std::fill(v.begin(), v.end(), 0);
    v[s0] = 1; act.assign(1, s0);
    for (int col = 0; col < 2 * n; col++) {
      act2.clear();
      for (uint32_t s : act) {
        u128 x = v[s];
        uint32_t R = full & ~s;
        for (uint32_t k = T.start[R]; k < T.start[R + 1]; k++) {
          uint32_t t = T.tt[k];
          if (w[t] == 0) act2.push_back(t);
          addmul(w[t], x, T.ways[k]);
        }
      }
      for (uint32_t s : act) v[s] = 0;
      std::swap(v, w); std::swap(act, act2);
      // states whose value cancelled to 0 cannot happen (all terms are positive)
    }
    u128 add = v[reflect(s0, m)];
    if (__builtin_add_overflow(total, add, &total)) { fprintf(stderr, "128-bit overflow\n"); abort(); }
  }
  return total;
}

static u128 T_value(int m, int n, int threads) {
  Trans T(m);
  uint32_t NS = 1u << m;
  std::atomic<uint32_t> next(0);
  std::vector<u128> parts(threads, 0);
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; t++) pool.emplace_back([&, t]() {
    for (;;) { uint32_t s = next++; if (s >= NS) break; parts[t] += partial(T, n, s, s + 1); }
  });
  for (auto& th : pool) th.join();
  u128 tot = 0; for (auto p : parts) tot += p;
  return tot;
}

// ---------------------------------------------------------------- resumable antidiagonal runs
// task = (m, chunk of start states); antidiagonal D holds T(m, D+2-m) for m = 2..D+1
struct Task { int m, n; uint32_t lo, hi; };
static std::vector<Task> make_tasks(int D) {
  std::vector<Task> out;
  for (int m = 2; m <= D + 1; m++) {
    int n = D + 2 - m;
    uint32_t NS = 1u << m;
    uint32_t chunks = std::min<uint32_t>(NS, m >= 12 ? 4096 : 64);
    for (uint32_t c = 0; c < chunks; c++) {
      uint32_t lo = (uint32_t)((uint64_t)NS * c / chunks), hi = (uint32_t)((uint64_t)NS * (c + 1) / chunks);
      out.push_back({m, n, lo, hi});
    }
  }
  return out;
}
struct DiagRes {
  std::map<int, u128> part;  // m -> partial sum
  void init() { part.clear(); }
  void merge(const DiagRes& o) { for (auto& kv : o.part) part[kv.first] += kv.second; }
  std::string fields() const {
    std::string s;
    for (auto& kv : part) s += (s.empty() ? "" : " ") + std::string("m") + std::to_string(kv.first) + "=" + str((i128)kv.second);
    return s.empty() ? "none=0" : s;
  }
  bool parse(const std::string& l) {
    size_t p = 0;
    while (p < l.size()) {  // tokens "m<digits>=<value>"
      size_t e = l.find(' ', p);
      std::string tok = l.substr(p, e == std::string::npos ? std::string::npos : e - p);
      size_t eq = tok.find('=');
      if (tok.size() > 2 && tok[0] == 'm' && isdigit((unsigned char)tok[1]) && eq != std::string::npos)
        part[atoi(tok.substr(1, eq - 1).c_str())] = (u128)tl::parse_i128(tok.substr(eq + 1));
      if (e == std::string::npos) break;
      p = e + 1;
    }
    return !part.empty() || l.find("none=0") != std::string::npos;
  }
};

static const char* KNOWN[] = {"6", "34", "10", "198", "46", "16", "1154", "220", "196", "38", "6726", "1054", "2704", "558",
                              "54", "39202", "5050", "37636", "9158", "1666", "142", "228486", "24196", "524176",
                              "151838", "64152", "6274"};

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s selftest | run D | status D | bfile D2   [--log F] [--threads T]\n", argv[0]); return 1; }
  std::string cmd = argv[1];
  int threads = (int)std::thread::hardware_concurrency();
  std::string log, prefix = "klein-d";
  std::vector<std::string> pos;
  for (int i = 2; i < argc; i++) {
    std::string s = argv[i];
    if (s == "--threads" && i + 1 < argc) threads = atoi(argv[++i]);
    else if (s == "--log" && i + 1 < argc) log = argv[++i];
    else if (s == "--log-prefix" && i + 1 < argc) prefix = argv[++i];
    else pos.push_back(s);
  }
  if (cmd == "selftest") {
    bool ok = true; int idx = 0;
    for (int D = 1; D <= 7 && idx < 27; D++)
      for (int m = 2; m <= D + 1 && idx < 27; m++, idx++) {
        std::string v = str((i128)T_value(m, D + 2 - m, threads));
        bool g = v == KNOWN[idx];
        printf("  [%s] T(%d,%d) = %s\n", g ? " ok " : "FAIL", m, D + 2 - m, v.c_str());
        ok = ok && g;
      }
    printf(ok ? "All 27 published terms reproduced.\n" : "SELFTEST FAILED - do not use the results.\n");
    return ok ? 0 : 1;
  }
  if (pos.empty()) { fprintf(stderr, "need D\n"); return 1; }
  int D = atoi(pos[0].c_str());
  if (cmd == "bfile") {  // b-file for antidiagonals 1..D from the logs (terms numbered from 1)
    int k = 1;
    for (int d = 1; d <= D; d++) {
      auto tasks = make_tasks(d);
      auto L = tl::read_log<DiagRes>(prefix + std::to_string(d) + ".log", "diag", d);
      bool done = (long)L.done.size() == (long)tasks.size();
      DiagRes g = tl::combine(L);
      for (int m = 2; m <= d + 1; m++, k++) {
        if (d <= 7 && k <= 27) { printf("%d %s\n", k, KNOWN[k - 1]); continue; }
        if (!done) { fprintf(stderr, "antidiagonal %d not finished\n", d); return 1; }
        printf("%d %s\n", k, str((i128)g.part[m]).c_str());
      }
    }
    return 0;
  }
  if (D < 1 || D + 1 > MAXM) { fprintf(stderr, "D must be 1..%d\n", MAXM - 1); return 1; }
  if (log.empty()) log = prefix + std::to_string(D) + ".log";
  auto tasks = make_tasks(D);
  auto show = [&](const DiagRes& g) {
    for (int m = 2; m <= D + 1; m++) {
      auto it = g.part.find(m);
      printf("  T(%d,%d) = %s\n", m, D + 2 - m, it == g.part.end() ? "?" : str((i128)it->second).c_str());
    }
  };
  if (cmd == "status") { tl::print_status<DiagRes>("diag", D, (long)tasks.size(), log, show); return 0; }
  if (cmd != "run") { fprintf(stderr, "unknown command\n"); return 1; }
  std::map<int, std::shared_ptr<Trans>> cache;
  std::mutex cm;
  auto getT = [&](int m) { std::lock_guard<std::mutex> g(cm); auto& p = cache[m]; if (!p) p = std::make_shared<Trans>(m); return p; };
  auto mk = [&]() -> std::function<DiagRes(long)> {
    return [&](long t) {
      const Task& k = tasks[t];
      DiagRes r; r.init();
      r.part[k.m] = partial(*getT(k.m), k.n, k.lo, k.hi);
      return r;
    };
  };
  if (!tl::run_tasks<DiagRes>("diag", D, (long)tasks.size(), log, threads, mk)) return 1;
  DiagRes g = tl::combine(tl::read_log<DiagRes>(log, "diag", D));
  printf("RESULT antidiagonal %d:\n", D); show(g);
  std::string line = "antidiagonal=" + std::to_string(D);
  for (int m = 2; m <= D + 1; m++) line += " T(" + std::to_string(m) + "," + std::to_string(D + 2 - m) + ")=" + str((i128)g.part[m]);
  tl::append_result("results.txt", line);
  return 0;
}
