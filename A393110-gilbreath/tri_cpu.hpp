// tri_cpu.hpp - CPU reference for one "slice" of the difference triangle.
//
// Input g[]: row-1 values (prime gaps) for columns 0 .. S+K-2 of the slice.
// Output: the deepest row k <= K that has an entry > 2 at a column < S.
// This is the same algorithm as the main verifier (quiet-row skipping),
// written against gaps instead of primes so CPU and GPU see identical input.
#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>

namespace tri {
using u16 = uint16_t;
using i64 = int64_t;
static const i64 NEG = INT64_MIN / 4;

static inline u16 ad(u16 a, u16 b) { return a > b ? (u16)(a - b) : (u16)(b - a); }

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

static inline int last_big(const u16* v, int L) {
  for (int i = L - 1; i >= 0; i--)
    if (v[i] > 2) return i;
  return -1;
}

struct SliceCPU {
  int K, B;
  bool skip = true;
  bool lucas = false;  // compute quiet-row carries with the XOR/Lucas shortcut (what the GPU does)
  std::vector<u16> a, b, t, carry;
  std::vector<i64> lastbad;
  SliceCPU(int K_, int B_) : K(K_), B(B_), a(B_), b(B_), t(K_ + 2), carry(K_ + 1), lastbad(K_ + 1) {}

  int run(const u16* g, i64 S) {
    int full = 0;
    std::fill(lastbad.begin(), lastbad.end(), NEG);
    auto rec = [&](int k, i64 j) {
      if (j > lastbad[k]) lastbad[k] = j;
      if (j < S && k > full) full = k;
    };
    // initial triangle from the first K row-1 values
    for (int i = 0; i < K; i++) t[i] = g[i];
    int len = K;
    for (int k = 1; k <= K; k++) {
      if (k > 1) {
        for (int i = 0; i + 1 < len; i++) t[i] = ad(t[i], t[i + 1]);
        len--;
      }
      for (int i = 0; i < len; i++)
        if (t[i] > 2) rec(k, i);
      carry[k] = t[len - 1];
    }
    const i64 total1 = S + K - 1;
    i64 C0 = K;
    while (C0 < total1) {
      int L = (int)std::min<i64>(B, total1 - C0);
      i64 P = C0 + 1;
      u16* out = a.data();
      u16* tmp = b.data();
      u16 mx = 0;
      for (int i = 0; i < L; i++) {
        out[i] = g[C0 + i];
        mx = out[i] > mx ? out[i] : mx;
      }
      int k = 1;
      for (;;) {
        i64 c0 = P - k;
        if (mx > 2) {
          if (c0 + L - 1 < S) {
            if (k > full) full = k;
            int q = last_big(out, L);
            if (c0 + q > lastbad[k]) lastbad[k] = c0 + q;
          } else {
            for (int i = 0; i < L; i++)
              if (out[i] > 2) rec(k, c0 + i);
          }
        }
        bool quiet = skip && L >= K + 1 && k < K && lastbad[k] < P - K;
        if (k == K || quiet) {
          carry[k] = out[L - 1];
          if (quiet) {
            int m = K - k;
            if (lucas) {
              for (int s = 1; s <= m; s++) {
                u16 x = 0;
                int i = s;
                for (;;) {
                  x ^= out[L - 1 - s + i];
                  if (i == 0) break;
                  i = (i - 1) & s;
                }
                carry[k + s] = x;
              }
            } else {
              for (int i = 0; i <= m; i++) t[i] = out[L - 1 - m + i];
              for (int s = 1; s <= m; s++) {
                for (int i = 0; i + s <= m; i++) t[i] = ad(t[i], t[i + 1]);
                carry[k + s] = t[m - s];
              }
            }
          }
          break;
        }
        u16 c = carry[k];
        carry[k] = out[L - 1];
        mx = step_row(out, c, tmp, L);
        std::swap(out, tmp);
        k++;
      }
      C0 += L;
    }
    return full;
  }
};

// straight from the definition (slow; for checking)
static inline int brute(const u16* g, i64 S, int K) {
  std::vector<u16> row(g, g + (S + K - 1));
  int full = 0;
  for (int k = 1; k <= K; k++) {
    if (k > 1) {
      for (size_t i = 0; i + 1 < row.size(); i++) row[i] = ad(row[i], row[i + 1]);
      row.pop_back();
    }
    for (i64 j = 0; j < S; j++)
      if (row[j] > 2) { full = k; break; }
  }
  return full;
}
}  // namespace tri
