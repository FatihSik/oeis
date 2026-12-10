// Extremal determinants and permanents of n x n Hessenberg-Toeplitz matrices whose n+1 distinct
// entries are the integers 1..n+1:
//   A403325 maximum determinant    A403326 minimum determinant
//   A403328 maximum permanent      A403329 minimum permanent
//
// The matrix has subdiagonal b, main diagonal a0 and superdiagonals a1..a(n-1) (so b, a0..a(n-1)
// is a permutation of 1..n+1). Expanding along the first column gives, with D_0 = P_0 = 1,
//   D_k = sum_{i=1..k} (-b)^(i-1) a_(i-1) D_(k-i)     (determinant of the leading k x k block)
//   P_k = sum_{i=1..k}    b ^(i-1) a_(i-1) P_(k-i)     (permanent of the leading k x k block)
// D_k depends only on b and a0..a(k-1), so a depth-first search over b, a0, a1, ... shares all
// prefix work. Every one of the (n+1)! matrices is evaluated exactly (__int128 arithmetic).
//
// The search is split into tasks, one per choice of (b, a0, a1, a2). Each finished task is
// appended to the log at once (fsync), so a run can be killed at any moment (e.g. a spot
// interruption) and resumed: finished tasks are never redone.
//
//   ./ht selftest                  check against the published terms for n = 2..10
//   ./ht run N [--log F] [--threads T]   exhaustive search for n = N, resumable
//   ./ht status N [--log F]        progress, best values so far, ETA
//
// Speed: the last three positions are filled in closed form (see last_two/last_three), so the
// deepest levels of the search cost O(1) per matrix instead of O(n).
//
// Build: g++ -O3 -std=c++17 -march=native -pthread -o ht ht.cpp   (-mcpu=native on ARM)
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <fcntl.h>
#include <functional>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>

typedef __int128 i128;
static const int MAXN = 22;

static std::string str(i128 x) {
  if (x == 0) return "0";
  bool neg = x < 0;
  unsigned __int128 u = neg ? -(unsigned __int128)x : (unsigned __int128)x;
  std::string s;
  while (u) { s.insert(s.begin(), char('0' + (int)(u % 10))); u /= 10; }
  return neg ? "-" + s : s;
}
static i128 parse(const std::string& s) {
  i128 v = 0; size_t i = 0; bool neg = false;
  if (!s.empty() && s[0] == '-') { neg = true; i = 1; }
  for (; i < s.size(); i++) v = v * 10 + (s[i] - '0');
  return neg ? -v : v;
}
static std::string now_iso() {
  char b[32]; time_t t = time(nullptr); strftime(b, sizeof b, "%Y-%m-%dT%H:%M:%S", gmtime(&t));
  return b;
}

// one extremum with the matrix that attains it: w[0] = b, w[1..n] = a0..a(n-1)
struct Ext { i128 v; int w[MAXN + 2]; };
struct Res {
  Ext dmax, dmin, pmax, pmin;
  void init() {
    dmax.v = pmax.v = -((i128)1 << 126);
    dmin.v = pmin.v = (i128)1 << 126;
    memset(dmax.w, 0, sizeof dmax.w); memset(dmin.w, 0, sizeof dmin.w);
    memset(pmax.w, 0, sizeof pmax.w); memset(pmin.w, 0, sizeof pmin.w);
  }
  void merge(const Res& o) {
    if (o.dmax.v > dmax.v) dmax = o.dmax;
    if (o.dmin.v < dmin.v) dmin = o.dmin;
    if (o.pmax.v > pmax.v) pmax = o.pmax;
    if (o.pmin.v < pmin.v) pmin = o.pmin;
  }
};

static int N;

struct Search {
  int b;
  i128 nb[MAXN + 1], pb[MAXN + 1];  // (-b)^i and b^i
  i128 C[MAXN + 1], Q[MAXN + 1];    // C[j] = (-b)^j a_j,  Q[j] = b^j a_j  (set when a_j is chosen)
  i128 D[MAXN + 1], P[MAXN + 1];
  int a[MAXN + 1];
  int rem[MAXN + 2], m;             // values not used yet, and how many
  Res r;

  inline void consider(i128 d, i128 p) {
    if (d > r.dmax.v || d < r.dmin.v || p > r.pmax.v || p < r.pmin.v) {
      int w[MAXN + 2]; w[0] = b;
      for (int i = 0; i < N; i++) w[i + 1] = a[i];
      if (d > r.dmax.v) { r.dmax.v = d; memcpy(r.dmax.w, w, sizeof w); }
      if (d < r.dmin.v) { r.dmin.v = d; memcpy(r.dmin.w, w, sizeof w); }
      if (p > r.pmax.v) { r.pmax.v = p; memcpy(r.pmax.w, w, sizeof w); }
      if (p < r.pmin.v) { r.pmin.v = p; memcpy(r.pmin.w, w, sizeof w); }
    }
  }
  inline void set(int j, int v) { a[j] = v; C[j] = nb[j] * v; Q[j] = pb[j] * v; }
  inline void step(int k) {  // a[k-1] is set: compute D_k, P_k
    i128 d = 0, p = 0;
    for (int i = 1; i <= k; i++) { d += C[i - 1] * D[k - i]; p += Q[i - 1] * P[k - i]; }
    D[k] = d; P[k] = p;
  }
  // a[0..N-3] are set and D, P known up to index N-2; two values x, y are left for
  // a[N-2], a[N-1]. With c_j = (-b)^j a_j:
  //   D_(N-1) = U + (-b)^(N-2) a_(N-2)
  //   D_N     = a_0 D_(N-1) + V + (-b)^(N-2) a_(N-2) D_1 + (-b)^(N-1) a_(N-1)
  // where U = sum_{i=1..N-2} c_(i-1) D_(N-1-i) and V = sum_{i=2..N-2} c_(i-1) D_(N-i)
  // depend only on a[0..N-3]. Same for the permanent with b^j. Needs N >= 4.
  void last_two() {
    i128 Ud = 0, Up = 0, Vd = 0, Vp = 0;
    for (int i = 1; i <= N - 2; i++) { Ud += C[i - 1] * D[N - 1 - i]; Up += Q[i - 1] * P[N - 1 - i]; }
    for (int i = 2; i <= N - 2; i++) { Vd += C[i - 1] * D[N - i]; Vp += Q[i - 1] * P[N - i]; }
    const i128 a0 = a[0], D1 = D[1], P1 = P[1];
    const i128 nb2 = nb[N - 2], nb1 = nb[N - 1], pb2 = pb[N - 2], pb1 = pb[N - 1];
    for (int s = 0; s < 2; s++) {
      int x = rem[s], y = rem[1 - s];
      a[N - 2] = x; a[N - 1] = y;
      i128 dn1 = Ud + nb2 * x, pn1 = Up + pb2 * x;
      i128 d = a0 * dn1 + Vd + nb2 * x * D1 + nb1 * y;
      i128 p = a0 * pn1 + Vp + pb2 * x * P1 + pb1 * y;
      consider(d, p);
    }
  }
  // a[0..N-4] are set and D, P known up to index N-3; three values are left for
  // a[N-3], a[N-2], a[N-1] = x, y, z. With c_j = (-b)^j a_j and B_j = (-b)^j:
  //   D_(N-2) = U + B_(N-3) x
  //   D_(N-1) = a_0 D_(N-2) + W1 + B_(N-3) x D_1 + B_(N-2) y
  //   D_N     = a_0 D_(N-1) + c_1 D_(N-2) + W2 + B_(N-3) x D_2 + B_(N-2) y D_1 + B_(N-1) z
  // where U = sum_{i=1..N-3} c_(i-1) D_(N-2-i), W1 = sum_{i=2..N-3} c_(i-1) D_(N-1-i) and
  // W2 = sum_{i=3..N-3} c_(i-1) D_(N-i) depend only on a[0..N-4]. Same for the permanent
  // with b^j. Needs N >= 6.
  void last_three() {
    i128 Ud = 0, Up = 0, W1d = 0, W1p = 0, W2d = 0, W2p = 0;
    for (int i = 1; i <= N - 3; i++) { Ud += C[i - 1] * D[N - 2 - i]; Up += Q[i - 1] * P[N - 2 - i]; }
    for (int i = 2; i <= N - 3; i++) { W1d += C[i - 1] * D[N - 1 - i]; W1p += Q[i - 1] * P[N - 1 - i]; }
    for (int i = 3; i <= N - 3; i++) { W2d += C[i - 1] * D[N - i]; W2p += Q[i - 1] * P[N - i]; }
    const i128 a0 = a[0], c1d = C[1], c1p = Q[1], D1 = D[1], D2 = D[2], P1 = P[1], P2 = P[2];
    const i128 B3 = nb[N - 3], B2 = nb[N - 2], B1 = nb[N - 1];
    const i128 E3 = pb[N - 3], E2 = pb[N - 2], E1 = pb[N - 1];
    static const int perm[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    for (int s = 0; s < 6; s++) {
      int x = rem[perm[s][0]], y = rem[perm[s][1]], z = rem[perm[s][2]];
      a[N - 3] = x; a[N - 2] = y; a[N - 1] = z;
      i128 dn2 = Ud + B3 * x;
      i128 dn1 = a0 * dn2 + W1d + B3 * x * D1 + B2 * y;
      i128 d = a0 * dn1 + c1d * dn2 + W2d + B3 * x * D2 + B2 * y * D1 + B1 * z;
      i128 pn2 = Up + E3 * x;
      i128 pn1 = a0 * pn2 + W1p + E3 * x * P1 + E2 * y;
      i128 p = a0 * pn1 + c1p * pn2 + W2p + E3 * x * P2 + E2 * y * P1 + E1 * z;
      consider(d, p);
    }
  }
  void rec(int k) {  // choose a[k-1] from rem[0..m-1]
    if (k == N - 2 && N >= 6) { last_three(); return; }
    if (k == N - 1 && N >= 4) { last_two(); return; }
    for (int idx = 0; idx < m; idx++) {
      int v = rem[idx];
      rem[idx] = rem[m - 1]; m--;
      set(k - 1, v); step(k);
      if (k == N) consider(D[N], P[N]); else rec(k + 1);
      m++; rem[m - 1] = rem[idx]; rem[idx] = v;
    }
  }
  // run one task: prefix = b, a0, a1, ... (length L, 1 <= L <= N+1)
  Res run(const std::vector<int>& pre) {
    r.init();
    bool used[MAXN + 2] = {false};
    b = pre[0]; used[b] = true;
    nb[0] = pb[0] = 1;
    for (int i = 1; i <= MAXN; i++) { nb[i] = nb[i - 1] * (-b); pb[i] = pb[i - 1] * b; }
    D[0] = P[0] = 1;
    int k = 0;
    for (size_t j = 1; j < pre.size(); j++) { k = (int)j; set(k - 1, pre[j]); used[pre[j]] = true; step(k); }
    m = 0;
    for (int v = 1; v <= N + 1; v++) if (!used[v]) rem[m++] = v;
    if (k == N) consider(D[N], P[N]); else rec(k + 1);
    return r;
  }
};

static std::vector<std::vector<int>> make_tasks(int n) {
  int L = std::min(4, n + 1);  // prefix: b, a0, a1, a2
  std::vector<std::vector<int>> out;
  std::vector<int> cur;
  std::vector<bool> used(n + 2, false);
  std::function<void()> go = [&]() {
    if ((int)cur.size() == L) { out.push_back(cur); return; }
    for (int v = 1; v <= n + 1; v++) if (!used[v]) {
      used[v] = true; cur.push_back(v); go(); cur.pop_back(); used[v] = false;
    }
  };
  go();
  return out;
}

static std::string wstr(const Ext& e) {
  std::string s = std::to_string(e.w[0]);
  for (int i = 1; i <= N; i++) s += "," + std::to_string(e.w[i]);
  return s;
}
static void wparse(const std::string& s, Ext& e) {
  int i = 0; const char* p = s.c_str();
  while (*p && i <= N) { e.w[i++] = (int)strtol(p, (char**)&p, 10); if (*p == ',') p++; }
}

static std::string field(const std::string& line, const std::string& key) {
  size_t p = line.find(" " + key + "=");
  if (p == std::string::npos) { if (line.rfind(key + "=", 0) == 0) p = 0; else return ""; } else p++;
  p += key.size() + 1;
  size_t e = line.find(' ', p);
  return line.substr(p, e == std::string::npos ? std::string::npos : e - p);
}

struct LogState { std::map<long, Res> done; double first = 0, last = 0; long ntimes = 0; };

static LogState read_log(const std::string& path, int n) {
  LogState L;
  FILE* f = fopen(path.c_str(), "r");
  if (!f) return L;
  char buf[4096];
  while (fgets(buf, sizeof buf, f)) {
    std::string line(buf);
    if (line.empty() || line.back() != '\n') continue;  // half-written last line
    line.pop_back();
    if (line[0] == '#' || line.rfind("task=", 0) != 0) continue;
    if (atoi(field(line, "n").c_str()) != n) continue;
    bool complete = true;  // a line must carry every field, ending with t=
    for (const char* k : {"dmax", "wdmax", "dmin", "wdmin", "pmax", "wpmax", "pmin", "wpmin", "t"})
      if (field(line, k).empty()) complete = false;
    if (!complete || line.find('#') != std::string::npos) continue;
    Res r;
    r.dmax.v = parse(field(line, "dmax")); wparse(field(line, "wdmax"), r.dmax);
    r.dmin.v = parse(field(line, "dmin")); wparse(field(line, "wdmin"), r.dmin);
    r.pmax.v = parse(field(line, "pmax")); wparse(field(line, "wpmax"), r.pmax);
    r.pmin.v = parse(field(line, "pmin")); wparse(field(line, "wpmin"), r.pmin);
    L.done[atol(field(line, "task").c_str())] = r;
    double t = atof(field(line, "t").c_str());
    if (t > 0) { if (L.first == 0 || t < L.first) L.first = t; if (t > L.last) L.last = t; L.ntimes++; }
  }
  fclose(f);
  return L;
}

static Res combine(const LogState& L) {
  Res g; g.init();
  for (auto& kv : L.done) g.merge(kv.second);
  return g;
}

static void print_res(const Res& g) {
  printf("  max determinant (A403325): %s   b,a = %s\n", str(g.dmax.v).c_str(), wstr(g.dmax).c_str());
  printf("  min determinant (A403326): %s   b,a = %s\n", str(g.dmin.v).c_str(), wstr(g.dmin).c_str());
  printf("  max permanent   (A403328): %s   b,a = %s\n", str(g.pmax.v).c_str(), wstr(g.pmax).c_str());
  printf("  min permanent   (A403329): %s   b,a = %s\n", str(g.pmin.v).c_str(), wstr(g.pmin).c_str());
}

static double wall() {
  return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
}

static int cmd_run(int n, const std::string& log, int threads) {
  N = n;
  auto tasks = make_tasks(n);
  LogState L = read_log(log, n);
  int fd = open(log.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
  if (fd < 0) { perror("open log"); return 1; }
  {  // if a previous run was killed in the middle of a line, end that line first
    FILE* f = fopen(log.c_str(), "r");
    if (f) {
      if (fseek(f, -1, SEEK_END) == 0 && fgetc(f) != '\n') { if (write(fd, "\n", 1) < 0) perror("write"); }
      fclose(f);
    }
  }
  std::string hdr = "# ht n=" + std::to_string(n) + " tasks=" + std::to_string(tasks.size()) +
                    " threads=" + std::to_string(threads) + " started=" + now_iso() + "\n";
  if (write(fd, hdr.data(), hdr.size()) < 0) perror("write");
  fsync(fd);
  printf("n=%d: %zu tasks, %zu already done, %d threads, log %s\n", n, tasks.size(), L.done.size(),
         threads, log.c_str());
  fflush(stdout);
  std::atomic<long> next(0), finished((long)L.done.size());
  std::mutex mu;
  double t0 = wall();
  long done0 = (long)L.done.size();
  auto worker = [&]() {
    Search S;
    for (;;) {
      long t = next++;
      if (t >= (long)tasks.size()) break;
      if (L.done.count(t)) continue;
      Res r = S.run(tasks[t]);
      char tb[32]; snprintf(tb, sizeof tb, "%.0f", wall());
      std::string line = "task=" + std::to_string(t) + " n=" + std::to_string(n) +
                         " dmax=" + str(r.dmax.v) + " wdmax=" + wstr(r.dmax) +
                         " dmin=" + str(r.dmin.v) + " wdmin=" + wstr(r.dmin) +
                         " pmax=" + str(r.pmax.v) + " wpmax=" + wstr(r.pmax) +
                         " pmin=" + str(r.pmin.v) + " wpmin=" + wstr(r.pmin) + " t=" + tb + "\n";
      std::lock_guard<std::mutex> g(mu);
      if (write(fd, line.data(), line.size()) < 0) perror("write");
      fsync(fd);
      long f = ++finished;
      if (f % 500 == 0 || f == (long)tasks.size()) {
        double el = wall() - t0, rate = (f - done0) / el;
        double eta = rate > 0 ? (tasks.size() - f) / rate : 0;
        printf("%s n=%d %ld/%zu tasks (%.2f%%), ETA %.1f h\n", now_iso().c_str(), n, f, tasks.size(),
               100.0 * f / tasks.size(), eta / 3600);
        fflush(stdout);
      }
    }
  };
  std::vector<std::thread> pool;
  for (int i = 0; i < threads; i++) pool.emplace_back(worker);
  for (auto& th : pool) th.join();
  close(fd);
  L = read_log(log, n);
  if (L.done.size() != tasks.size()) { fprintf(stderr, "incomplete: %zu of %zu\n", L.done.size(), tasks.size()); return 1; }
  Res g = combine(L);
  printf("RESULT n=%d (all %zu tasks done):\n", n, tasks.size());
  print_res(g);
  FILE* rf = fopen("results.txt", "a");
  if (rf) {
    fprintf(rf, "n=%d maxdet=%s mindet=%s maxperm=%s minperm=%s | wdmax=%s wdmin=%s wpmax=%s wpmin=%s | %s\n", n,
            str(g.dmax.v).c_str(), str(g.dmin.v).c_str(), str(g.pmax.v).c_str(), str(g.pmin.v).c_str(),
            wstr(g.dmax).c_str(), wstr(g.dmin).c_str(), wstr(g.pmax).c_str(), wstr(g.pmin).c_str(),
            now_iso().c_str());
    fclose(rf);
  }
  return 0;
}

static int cmd_status(int n, const std::string& log) {
  N = n;
  size_t total = make_tasks(n).size();
  LogState L = read_log(log, n);
  printf("n=%d: %zu of %zu tasks done (%.2f%%)\n", n, L.done.size(), total, 100.0 * L.done.size() / total);
  if (L.ntimes > 1 && L.last > L.first) {
    double rate = (L.ntimes - 1) / (L.last - L.first);
    printf("rate %.1f tasks/min, ETA %.1f h if the machine keeps running\n", rate * 60,
           (total - L.done.size()) / rate / 3600);
  }
  if (!L.done.empty()) {
    printf(L.done.size() == total ? "Final values:\n" : "Best so far (not final until 100%%):\n");
    print_res(combine(L));
  }
  return 0;
}

// published terms, n = 0..10 (OEIS, Dec 2026)
static const char* KNOWN[4][11] = {
    {"1", "1", "7", "60", "715", "12581", "280915", "7742008", "247870665", "9102483064", "375143740311"},
    {"1", "1", "-5", "-31", "-439", "-6176", "-134847", "-2794105", "-85175504", "-2686447451", "-96497752372"},
    {"1", "1", "11", "121", "2053", "46981", "1347343", "46313751", "1911086344", "89231521149", "4649674348144"},
    {"1", "1", "7", "24", "82", "280", "956", "3264", "11144", "38048", "129904"}};

static int cmd_selftest() {
  bool ok = true;
  for (int n = 2; n <= 10; n++) {
    N = n;
    auto tasks = make_tasks(n);
    Res g; g.init();
    Search S;
    for (auto& t : tasks) g.merge(S.run(t));
    bool m = str(g.dmax.v) == KNOWN[0][n] && str(g.dmin.v) == KNOWN[1][n] && str(g.pmax.v) == KNOWN[2][n] &&
             str(g.pmin.v) == KNOWN[3][n];
    printf("  [%s] n=%d: %s %s %s %s\n", m ? " ok " : "FAIL", n, str(g.dmax.v).c_str(), str(g.dmin.v).c_str(),
           str(g.pmax.v).c_str(), str(g.pmin.v).c_str());
    ok = ok && m;
  }
  printf(ok ? "All tests passed.\n" : "SELFTEST FAILED - do not use the results.\n");
  return ok ? 0 : 1;
}

int main(int argc, char** argv) {
  if (argc < 2) {
    fprintf(stderr, "usage: %s selftest | run N [--log F] [--threads T] | status N [--log F]\n", argv[0]);
    return 1;
  }
  std::string cmd = argv[1];
  if (cmd == "selftest") return cmd_selftest();
  if (argc < 3) { fprintf(stderr, "need N\n"); return 1; }
  int n = atoi(argv[2]);
  if (n < 2 || n > MAXN - 1) { fprintf(stderr, "N must be 2..%d\n", MAXN - 1); return 1; }
  std::string log = "ht-n" + std::to_string(n) + ".log";
  int threads = (int)std::thread::hardware_concurrency();
  for (int i = 3; i < argc; i++) {
    std::string a = argv[i];
    if (a == "--log" && i + 1 < argc) log = argv[++i];
    else if (a == "--threads" && i + 1 < argc) threads = atoi(argv[++i]);
    else { fprintf(stderr, "unknown option %s\n", a.c_str()); return 1; }
  }
  if (cmd == "run") return cmd_run(n, log, threads);
  if (cmd == "status") return cmd_status(n, log);
  fprintf(stderr, "unknown command %s\n", cmd.c_str());
  return 1;
}
