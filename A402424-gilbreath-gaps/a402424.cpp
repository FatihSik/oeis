// A402424: smallest k such that the k-th and all later rows of the triangle of
// iterated absolute differences of the first n prime gaps contain no entry > 2
// (row 0 is the row of the n gaps itself).
//
// Method: adding the (n+1)-th gap appends one entry to every row of the triangle.
// Keeping only the last entry of each row, the new entries are
//   new[0] = g,  new[j+1] = |new[j] - old[j]|,
// so the whole sequence up to N costs about N^2/2 simple steps and N bytes of memory.
// a(n) = 1 + (largest row index holding an entry > 2 so far), or 0 if there is none.
// That index never decreases, because entries are only ever added.
//
// Build:  g++ -O3 -march=native -o a402424 a402424.cpp      (-mcpu=native on Apple Silicon)
// Run:    ./a402424 N [bfile]   prints a(1..N) as "n a(n)" lines (b-file format)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>

int main(int argc, char** argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s N [out.txt]\n", argv[0]); return 1; }
  const long N = atol(argv[1]);
  FILE* out = argc > 2 ? fopen(argv[2], "w") : stdout;
  if (!out) { perror("open"); return 1; }

  // sieve enough primes for N gaps (N+1 primes): p_k < k(ln k + ln ln k) for k >= 6
  double k = (double)(N + 1) + 10;
  long lim = (long)(k * (std::log(k) + std::log(std::log(k)))) + 100;
  std::vector<uint8_t> comp(lim + 1, 0);
  std::vector<long> p;
  p.reserve(N + 2);
  for (long i = 2; i <= lim && (long)p.size() < N + 1; i++) {
    if (comp[i]) continue;
    p.push_back(i);
    for (long m = i * i; m <= lim; m += i) comp[m] = 1;
  }
  if ((long)p.size() < N + 1) { fprintf(stderr, "sieve too small\n"); return 1; }

  // last entry of each row; entries never exceed the largest gap, so 16 bits is plenty
  std::vector<uint16_t> last(N, 0);
  long maxbad = -1;  // largest row index with an entry > 2
  for (long n = 1; n <= N; n++) {
    uint16_t cur = (uint16_t)(p[n] - p[n - 1]);  // n-th gap = new entry of row 0
    long rows = n - 1;                            // rows 0..n-2 already exist
    uint16_t* L = last.data();
    long bad = -1;
    for (long j = 0; j < rows; j++) {
      if (cur > 2) bad = j;
      uint16_t old = L[j];
      L[j] = cur;
      cur = (uint16_t)(cur > old ? cur - old : old - cur);
    }
    if (cur > 2) bad = rows;  // new row n-1 (a single entry)
    L[rows] = cur;
    if (bad > maxbad) maxbad = bad;
    fprintf(out, "%ld %ld\n", n, maxbad + 1);
  }
  if (out != stdout) fclose(out);
  return 0;
}
