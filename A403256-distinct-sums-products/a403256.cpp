// a403256.cpp - OEIS A403256: number of permutations p of [n] such that the n sums i + p(i) are
// pairwise distinct and the n products i * p(i) are pairwise distinct.
//
// Method: depth-first search over p(1), p(2), ..., p(n) (this natural row order gave the smallest
// search tree among the orders tried), with bitmasks for the used values and sums and a byte table for
// the used products.
//
// Symmetry: p and its inverse p^-1 have the same set of pairs (i, p(i)) with coordinates swapped, so
// both or neither are counted. Comparing v = p(1) with j = p^-1(1) (the row that receives value 1):
//   v = 1 or j = v  ->  counted once  (p and p^-1 fall in this same class)
//   j > v           ->  counted twice (stands for p^-1 too, which has j < v)
//   j < v           ->  skipped
// so rows 2..v-1 may never take the value 1. This roughly halves the work.
//
// The search is split into tasks by p(1), p(2), p(3) (and p(4) for n >= 19). Finished tasks are logged
// at once, so the run can be stopped and resumed at any time (see tasklog.hpp).
//
//   ./a403256 selftest                    counts for n = 1..14 against the published terms
//   ./a403256 run N [--log F] [--threads T]
//   ./a403256 plain N [--log F] [--threads T]   same count without the symmetry (independent cross-check)
//   ./a403256 status N [--log F]
//
// Build: g++ -O3 -std=c++17 -march=native -pthread -o a403256 a403256.cpp   (-mcpu=native on ARM)
#include "tasklog.hpp"

using tl::str;
static const int MAXN = 24;
static int N;

struct CountRes {
  u128 count; long nodes;
  void init() { count = 0; nodes = 0; }
  void merge(const CountRes& o) { count += o.count; nodes += o.nodes; }
  std::string fields() const { return "count=" + str((i128)count) + " nodes=" + std::to_string(nodes); }
  bool parse(const std::string& l) {
    std::string c = tl::field(l, "count"), nd = tl::field(l, "nodes");
    if (c.empty() || nd.empty()) return false;
    count = (u128)tl::parse_i128(c); nodes = atol(nd.c_str());
    return true;
  }
};

static int prefix_len(int n) { return n >= 19 ? 4 : std::min(3, n); }

static std::vector<std::vector<int>> make_tasks(int n) {
  int L = prefix_len(n);
  std::vector<std::vector<int>> out;
  std::vector<int> cur;
  std::vector<bool> used(n + 1, false);
  std::function<void()> go = [&]() {
    if ((int)cur.size() == L) { out.push_back(cur); return; }
    for (int v = 1; v <= n; v++) if (!used[v]) { used[v] = true; cur.push_back(v); go(); cur.pop_back(); used[v] = false; }
  };
  go();
  return out;
}

struct Search {
  bool sym = true;  // false: plain count without the inverse symmetry (cross-check mode)
  uint8_t prodUsed[MAXN * MAXN + 1];
  int v1;           // p(1)
  long nodes;
  uint32_t full;    // bits 1..N
  // row i (1-based); w = weight once value 1 is placed (0 = not yet)
  u128 rec(int i, uint32_t usedVals, uint64_t usedSums, int w) {
    if (i > N) return (u128)w;
    u128 cnt = 0;
    uint32_t avail = ~usedVals & full;
    if (w == 0 && i < v1) avail &= ~2u;  // value 1 may not go to rows 2..v1-1
    while (avail) {
      int v = __builtin_ctz(avail); avail &= avail - 1;
      int s = i + v;
      if (usedSums >> s & 1) continue;
      int pr = i * v;
      if (prodUsed[pr]) continue;
      nodes++;
      int w2 = w;
      if (v == 1 && w == 0) w2 = (i == v1) ? 1 : 2;
      prodUsed[pr] = 1;
      cnt += rec(i + 1, usedVals | (1u << v), usedSums | (1ull << s), w2);
      prodUsed[pr] = 0;
    }
    return cnt;
  }
  CountRes run(const std::vector<int>& pre) {
    CountRes r; r.init();
    memset(prodUsed, 0, sizeof prodUsed);
    full = (uint32_t)(((1ull << (N + 1)) - 1) & ~1ull);
    nodes = 0;
    v1 = sym ? pre[0] : 0;
    uint32_t usedVals = 0; uint64_t usedSums = 0; int w = (!sym || v1 == 1) ? 1 : 0;
    for (size_t k = 0; k < pre.size(); k++) {
      int i = (int)k + 1, v = pre[k];
      if (usedVals >> v & 1) return r;
      if (usedSums >> (i + v) & 1) return r;
      if (prodUsed[i * v]) return r;
      if (v == 1 && w == 0) { if (i < v1) return r; w = (i == v1) ? 1 : 2; }
      usedVals |= 1u << v; usedSums |= 1ull << (i + v); prodUsed[i * v] = 1;
    }
    r.count = rec((int)pre.size() + 1, usedVals, usedSums, w);
    r.nodes = nodes;
    return r;
  }
};

// plain count without the symmetry, for cross-checking
static uint64_t plain(int n) {
  struct P {
    int n; uint8_t pu[MAXN * MAXN + 1] = {0};
    uint64_t rec(int i, uint32_t uv, uint64_t us) {
      if (i > n) return 1;
      uint64_t c = 0;
      for (int v = 1; v <= n; v++) {
        if (uv >> v & 1 || us >> (i + v) & 1 || pu[i * v]) continue;
        pu[i * v] = 1; c += rec(i + 1, uv | 1u << v, us | 1ull << (i + v)); pu[i * v] = 0;
      }
      return c;
    }
  } p; p.n = n;
  return p.rec(1, 0, 0);
}

static CountRes count_all(int n, int threads) {
  N = n;
  auto tasks = make_tasks(n);
  std::vector<CountRes> parts(threads);
  std::atomic<size_t> next(0);
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; t++) pool.emplace_back([&, t]() {
    Search S; parts[t].init();
    for (;;) { size_t i = next++; if (i >= tasks.size()) break; parts[t].merge(S.run(tasks[i])); }
  });
  for (auto& th : pool) th.join();
  CountRes g; g.init();
  for (auto& p : parts) g.merge(p);
  return g;
}

// published terms, n = 0..16 (OEIS, Dec 2026)
static const char* KNOWN[] = {"1", "1", "1", "3", "7", "21", "61", "299", "1417", "8169", "48755", "374919", "2554873",
                              "23240879", "202949613", "1872649985", "18646486557"};

static int cmd_selftest(int threads, int upto) {
  bool ok = true;
  for (int n = 1; n <= 10; n++) {
    uint64_t a = plain(n);
    CountRes g = count_all(n, threads);
    bool m = str((i128)g.count) == KNOWN[n] && std::to_string(a) == KNOWN[n];
    printf("  [%s] n=%2d: %s (plain search %llu)\n", m ? " ok " : "FAIL", n, str((i128)g.count).c_str(), (unsigned long long)a);
    ok = ok && m;
  }
  for (int n = 11; n <= upto; n++) {
    CountRes g = count_all(n, threads);
    bool m = str((i128)g.count) == KNOWN[n];
    printf("  [%s] n=%2d: %s  (%ld nodes)\n", m ? " ok " : "FAIL", n, str((i128)g.count).c_str(), g.nodes);
    ok = ok && m;
  }
  printf(ok ? "All tests passed.\n" : "SELFTEST FAILED - do not use the results.\n");
  return ok ? 0 : 1;
}

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s selftest [UPTO] | run N | plain N | status N   [--log F] [--threads T]\n", argv[0]); return 1; }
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
  if (cmd == "selftest") return cmd_selftest(threads, pos.empty() ? 13 : std::min(16, atoi(pos[0].c_str())));
  if (pos.empty()) { fprintf(stderr, "need N\n"); return 1; }
  int n = atoi(pos[0].c_str());
  if (n < 4 || n > 22) { fprintf(stderr, "N must be 4..22\n"); return 1; }
  N = n;
  if (log.empty()) log = "a403256-n" + std::to_string(n) + ".log";
  auto tasks = make_tasks(n);
  auto show = [&](const CountRes& g) { printf("  count %s  (%ld search nodes)\n", str((i128)g.count).c_str(), g.nodes); };
  bool sym = cmd != "plain";
  std::string tag = sym ? "count" : "plain";
  if (!sym && log == "a403256-n" + std::to_string(n) + ".log") log = "a403256-plain-n" + std::to_string(n) + ".log";
  if (cmd == "status") { tl::print_status<CountRes>(tag, n, (long)tasks.size(), log, show); return 0; }
  if (cmd != "run" && cmd != "plain") { fprintf(stderr, "unknown command\n"); return 1; }
  auto mk = [&]() -> std::function<CountRes(long)> {
    auto S = std::make_shared<Search>();
    S->sym = sym;
    return [S, &tasks](long t) { return S->run(tasks[t]); };
  };
  if (!tl::run_tasks<CountRes>(tag, n, (long)tasks.size(), log, threads, mk)) return 1;
  CountRes g = tl::combine(tl::read_log<CountRes>(log, tag, n));
  printf("RESULT %s n=%d:\n", sym ? "(with symmetry)" : "(plain, no symmetry)", n); show(g);
  std::string known = n <= 16 ? std::string(" (published: ") + KNOWN[n] + (str((i128)g.count) == KNOWN[n] ? ", matches)" : ", MISMATCH)") : "";
  printf("%s\n", known.c_str());
 tl::append_result("results.txt", std::string(sym ? "" : "plain ") + "n=" + std::to_string(n) + " A403256=" + str((i128)g.count) + " nodes=" +
                    std::to_string(g.nodes) + known);
  return (n <= 16 && str((i128)g.count) != KNOWN[n]) ? 1 : 0;
}
