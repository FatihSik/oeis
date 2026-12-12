// tasklog.hpp - shared machinery for long exhaustive searches that must survive interruptions
// (spot-instance stops, reboots, Ctrl-C).
//
// The search is split into numbered tasks. A pool of threads runs them; each finished task is
// appended to a log file as one line "task=ID mode=M n=N <key=value ...> t=UNIXTIME" at
// once. On restart, finished tasks are read back and skipped, so no work is lost except the
// tasks that were in progress. A line is only trusted if it is complete (ends with t=...).
//
// A result type R must provide:
//   void init();                                  // identity for merge
//   void merge(const R& o);                       // combine two task results
//   std::string fields() const;                   // "k1=v1 k2=v2 ..." (no spaces in values)
//   bool parse(const std::string& line);          // read back the fields; false if incomplete
#pragma once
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
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>

typedef __int128 i128;
typedef unsigned __int128 u128;

namespace tl {

inline std::string str(i128 x) {
  if (x == 0) return "0";
  bool neg = x < 0;
  u128 u = neg ? -(u128)x : (u128)x;
  std::string s;
  while (u) { s.insert(s.begin(), char('0' + (int)(u % 10))); u /= 10; }
  return neg ? "-" + s : s;
}
inline i128 parse_i128(const std::string& s) {
  i128 v = 0; size_t i = 0; bool neg = false;
  if (!s.empty() && s[0] == '-') { neg = true; i = 1; }
  for (; i < s.size(); i++) v = v * 10 + (s[i] - '0');
  return neg ? -v : v;
}
inline std::string now_iso() {
  char b[32]; time_t t = time(nullptr); strftime(b, sizeof b, "%Y-%m-%dT%H:%M:%S", gmtime(&t));
  return b;
}
inline double wall() {
  return std::chrono::duration<double>(std::chrono::system_clock::now().time_since_epoch()).count();
}
// value of " key=..." in a log line ("" if absent)
inline std::string field(const std::string& line, const std::string& key) {
  size_t p = line.find(" " + key + "=");
  if (p == std::string::npos) { if (line.rfind(key + "=", 0) == 0) p = 0; else return ""; } else p++;
  p += key.size() + 1;
  size_t e = line.find(' ', p);
  return line.substr(p, e == std::string::npos ? std::string::npos : e - p);
}
inline std::string join(const std::vector<int>& v) {
  std::string s;
  for (size_t i = 0; i < v.size(); i++) { if (i) s += ","; s += std::to_string(v[i]); }
  return s;
}
inline std::vector<int> split_ints(const std::string& s) {
  std::vector<int> v; const char* p = s.c_str();
  while (*p) { v.push_back((int)strtol(p, (char**)&p, 10)); if (*p == ',') p++; else break; }
  return v;
}

template <class R>
struct LogState { std::map<long, R> done; double first = 0, last = 0; long ntimes = 0; };

// read every complete task line for this tag (e.g. "perm") and n
template <class R>
LogState<R> read_log(const std::string& path, const std::string& tag, int n) {
  LogState<R> L;
  FILE* f = fopen(path.c_str(), "r");
  if (!f) return L;
  std::string line; char buf[8192];
  while (fgets(buf, sizeof buf, f)) {
    line += buf;
    if (line.empty() || line.back() != '\n') continue;  // long line continues, or half-written last line
    line.pop_back();
    std::string l = line; line.clear();
    if (l.empty() || l[0] == '#' || l.rfind("task=", 0) != 0) continue;
    if (field(l, "mode") != tag || atoi(field(l, "n").c_str()) != n) continue;
    if (field(l, "t").empty()) continue;
    R r; r.init();
    if (!r.parse(l)) continue;
    L.done[atol(field(l, "task").c_str())] = r;
    double t = atof(field(l, "t").c_str());
    if (t > 0) { if (L.first == 0 || t < L.first) L.first = t; if (t > L.last) L.last = t; L.ntimes++; }
  }
  fclose(f);
  return L;
}

template <class R>
R combine(const LogState<R>& L) {
  R g; g.init();
  for (auto& kv : L.done) g.merge(kv.second);
  return g;
}

// Runs tasks 0..ntasks-1 with `threads` threads. make_worker() is called once per thread and
// returns a function that runs one task. Returns true when every task is in the log.
template <class R>
bool run_tasks(const std::string& tag, int n, long ntasks, const std::string& log, int threads,
               std::function<std::function<R(long)>()> make_worker, int report_every = 0) {
  LogState<R> L = read_log<R>(log, tag, n);
  int fd = open(log.c_str(), O_WRONLY | O_CREAT | O_APPEND, 0644);
  if (fd < 0) { perror("open log"); return false; }
  {  // a previous run killed mid-line: end that line first
    FILE* f = fopen(log.c_str(), "r");
    if (f) {
      if (fseek(f, -1, SEEK_END) == 0 && fgetc(f) != '\n') { if (write(fd, "\n", 1) < 0) perror("write"); }
      fclose(f);
    }
  }
  std::string hdr = "# mode=" + tag + " n=" + std::to_string(n) + " tasks=" + std::to_string(ntasks) +
                    " threads=" + std::to_string(threads) + " started=" + now_iso() + "\n";
  if (write(fd, hdr.data(), hdr.size()) < 0) perror("write");
  fsync(fd);
  printf("%s n=%d: %ld tasks, %zu already done, %d threads, log %s\n", tag.c_str(), n, ntasks, L.done.size(),
         threads, log.c_str());
  fflush(stdout);
  if (report_every <= 0) report_every = (int)std::max<long>(1, ntasks / 200);
  std::atomic<long> next(0), finished((long)L.done.size());
  std::mutex mu;
  double t0 = wall(), last_sync = 0;
  long done0 = (long)L.done.size();
  auto body = [&]() {
    std::function<R(long)> work = make_worker();
    for (;;) {
      long t = next++;
      if (t >= ntasks) break;
      if (L.done.count(t)) continue;
      R r = work(t);
      char tb[32]; snprintf(tb, sizeof tb, "%.0f", wall());
      std::string line = "task=" + std::to_string(t) + " mode=" + tag + " n=" + std::to_string(n) + " " +
                         r.fields() + " t=" + tb + "\n";
      std::lock_guard<std::mutex> g(mu);
      if (write(fd, line.data(), line.size()) < 0) perror("write");
      // write() reaches the OS at once, which survives the program being killed; fsync (needed only
      // for a sudden power loss) is rate-limited so that many short tasks do not queue on the disk
      double nowt = wall();
      if (nowt - last_sync >= 1.0) { fsync(fd); last_sync = nowt; }
      long f = ++finished;
      if (f % report_every == 0 || f == ntasks) {
        double el = wall() - t0, rate = (f - done0) / std::max(el, 1e-9);
        double eta = rate > 0 ? (ntasks - f) / rate : 0;
        printf("%s %s n=%d %ld/%ld tasks (%.2f%%), ETA %.2f h\n", now_iso().c_str(), tag.c_str(), n, f, ntasks,
               100.0 * f / ntasks, eta / 3600);
        fflush(stdout);
      }
    }
  };
  std::vector<std::thread> pool;
  for (int i = 0; i < threads; i++) pool.emplace_back(body);
  for (auto& th : pool) th.join();
  fsync(fd);
  close(fd);
  L = read_log<R>(log, tag, n);
  if ((long)L.done.size() != ntasks) {
    fprintf(stderr, "incomplete: %zu of %ld tasks\n", L.done.size(), ntasks);
    return false;
  }
  return true;
}

template <class R>
void print_status(const std::string& tag, int n, long ntasks, const std::string& log,
                  std::function<void(const R&)> show) {
  LogState<R> L = read_log<R>(log, tag, n);
  printf("%s n=%d: %zu of %ld tasks done (%.2f%%)\n", tag.c_str(), n, L.done.size(), ntasks,
         100.0 * L.done.size() / ntasks);
  if (L.ntimes > 1 && L.last > L.first) {
    double rate = (L.ntimes - 1) / (L.last - L.first);
    printf("rate %.1f tasks/min, ETA %.2f h if the machine keeps running\n", rate * 60,
           (ntasks - L.done.size()) / rate / 3600);
  }
  if (!L.done.empty()) {
    printf((long)L.done.size() == ntasks ? "Final:\n" : "So far (not final until 100%%):\n");
    show(combine(L));
  }
}

inline void append_result(const std::string& path, const std::string& line) {
  FILE* f = fopen(path.c_str(), "a");
  if (!f) { perror(path.c_str()); return; }
  fprintf(f, "%s | %s\n", line.c_str(), now_iso().c_str());
  fclose(f);
}

}  // namespace tl
