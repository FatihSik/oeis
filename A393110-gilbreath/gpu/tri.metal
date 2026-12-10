// tri.metal - one threadgroup works through one slice of the difference triangle.
// The host prepends:  #define KMAX ..  #define BLK ..  #define TG ..
// Same algorithm as tri_cpu.hpp (SliceCPU with lucas = true):
//   rows are computed block by block; threads split the columns of each row;
//   once a row is provably 0/2-only near the block, the deeper rows are skipped
//   and their carries come from the XOR (Lucas) formula.
// v2: no threadgroup pointers and no threadgroup atomics (simpler for the compiler).
#include <metal_stdlib>
using namespace metal;

struct Params {
  long S;     // columns per slice
  long base;  // first slice index of this dispatch
  int K;      // rows tracked (<= KMAX)
  int pad;
};

#define NSG (TG / 32)

static inline ushort ad(ushort a, ushort b) { return a > b ? (ushort)(a - b) : (ushort)(b - a); }

kernel void tri(device const ushort* gaps [[buffer(0)]],
                device int* outFull [[buffer(1)]],
                constant Params& P [[buffer(2)]],
                uint tg [[threadgroup_position_in_grid]],
                uint utid [[thread_index_in_threadgroup]],
                uint lane [[thread_index_in_simdgroup]],
                uint sgi [[simdgroup_index_in_threadgroup]]) {
  threadgroup ushort buf[2 * BLK];
  threadgroup ushort carry[KMAX + 1];
  threadgroup int lastbad[KMAX + 1];
  threadgroup int redLb[NSG];
  threadgroup int redCnt[NSG];
  threadgroup int sh[5];  // 0 full, 1 done, 2 quiet, 3 cprev

  const int tid = (int)utid;
  const int K = P.K;
  const long S = P.S;
  const long slice = P.base + (long)tg;
  device const ushort* g = gaps + slice * S;
  const int NEG = -1073741824;

  for (int i = tid; i <= K; i += TG) lastbad[i] = NEG;
  if (tid == 0) sh[0] = 0;
  int ao = 0;    // offset of the current row in buf
  int bo = BLK;  // offset of the next row
  for (int i = tid; i < K; i += TG) buf[ao + i] = g[i];
  threadgroup_barrier(mem_flags::mem_threadgroup);

  // ---- initial triangle: row k has K+1-k entries, columns 0 .. K-k
  int len = K;
  for (int k = 1; k <= K; k++) {
    if (k > 1) {
      for (int i = tid; i < len - 1; i += TG) buf[bo + i] = ad(buf[ao + i], buf[ao + i + 1]);
      threadgroup_barrier(mem_flags::mem_threadgroup);
      int t = ao; ao = bo; bo = t;
      len--;
    }
    int lb = -1;
    int cnt = 0;
    for (int i = tid; i < len; i += TG)
      if (buf[ao + i] > 2) { lb = max(lb, i); if ((long)i < S) cnt = 1; }
    lb = simd_max(lb);
    cnt = simd_max(cnt);
    if (lane == 0) { redLb[sgi] = lb; redCnt[sgi] = cnt; }
    threadgroup_barrier(mem_flags::mem_threadgroup);
    if (tid == 0) {
      int v = -1, c = 0;
      for (int s = 0; s < NSG; s++) { v = max(v, redLb[s]); c = max(c, redCnt[s]); }
      if (v >= 0 && v > lastbad[k]) lastbad[k] = v;
      if (c != 0 && k > sh[0]) sh[0] = k;
      carry[k] = buf[ao + len - 1];
    }
    threadgroup_barrier(mem_flags::mem_threadgroup);
  }

  // ---- stream the rest of the slice in blocks of BLK row-1 values
  const long total1 = S + K - 1;
  long C0 = K;
  while (C0 < total1) {
    const long rem = total1 - C0;
    const int L = rem < (long)BLK ? (int)rem : BLK;
    const long Pp = C0 + 1;

    // row 1 of this block: columns C0 .. C0+L-1
    int lb = -1;
    int cnt = 0;
    for (int i = tid; i < L; i += TG) {
      ushort v = g[C0 + i];
      buf[ao + i] = v;
      if (v > 2) { lb = max(lb, i); if (C0 + i < S) cnt = 1; }
    }

    int k = 1;
    while (true) {
      // reduce the "entry > 2" information for row k
      lb = simd_max(lb);
      cnt = simd_max(cnt);
      if (lane == 0) { redLb[sgi] = lb; redCnt[sgi] = cnt; }
      threadgroup_barrier(mem_flags::mem_threadgroup);
      if (tid == 0) {
        int v = -1, c = 0;
        for (int s = 0; s < NSG; s++) { v = max(v, redLb[s]); c = max(c, redCnt[s]); }
        long c0 = Pp - k;
        if (v >= 0) {
          long col = c0 + v;
          if (col > (long)lastbad[k]) lastbad[k] = (int)col;
        }
        if (c != 0 && k > sh[0]) sh[0] = k;
        bool quiet = (L >= K + 1) && (k < K) && ((long)lastbad[k] < Pp - K);
        sh[2] = quiet ? 1 : 0;
        sh[1] = (k == K || quiet) ? 1 : 0;
        sh[3] = (int)carry[k];
        carry[k] = buf[ao + L - 1];
      }
      threadgroup_barrier(mem_flags::mem_threadgroup);
      const int done = sh[1];
      const int quiet = sh[2];
      const ushort cp = (ushort)sh[3];
      if (done != 0) {
        if (quiet != 0) {
          // rows k+1..K are 0/2-only here; carry of row k+s = XOR over i subset of s
          const int m = K - k;
          for (int s = 1 + tid; s <= m; s += TG) {
            ushort x = 0;
            int i = s;
            while (true) {
              x = (ushort)(x ^ buf[ao + L - 1 - s + i]);
              if (i == 0) break;
              i = (i - 1) & s;
            }
            carry[k + s] = x;
          }
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
        break;
      }
      // row k+1 from row k
      const long c1 = Pp - (k + 1);
      lb = -1;
      cnt = 0;
      for (int i = tid; i < L; i += TG) {
        ushort v = (i == 0) ? ad(cp, buf[ao]) : ad(buf[ao + i - 1], buf[ao + i]);
        buf[bo + i] = v;
        if (v > 2) { lb = max(lb, i); if (c1 + i < S) cnt = 1; }
      }
      int t = ao; ao = bo; bo = t;
      k++;
    }
    C0 += L;
  }
  if (tid == 0) outFull[slice] = sh[0];
}
