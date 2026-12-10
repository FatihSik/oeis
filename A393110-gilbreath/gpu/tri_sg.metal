// tri_sg.metal - v3 kernel: one SIMD group (32 threads) per slice, no threadgroup barriers.
// The host prepends:  #define KMAX ..  #define E ..  #define SGN ..
//   E   = row entries held by each thread in registers (block = 32*E columns, must be > K)
//   SGN = SIMD groups per threadgroup (each works on its own slice)
// Thread `lane` holds columns lane*E .. lane*E+E-1 of the current row. Neighbouring
// values cross threads with simd shuffles. Algorithm = tri_cpu.hpp (SliceCPU, lucas = true).
#include <metal_stdlib>
using namespace metal;

#define BLK (E * 32)

struct Params {
  int K;
  int nslices;
  int pad0;
  int pad1;
};

static inline ushort ad(ushort a, ushort b) { return a > b ? (ushort)(a - b) : (ushort)(b - a); }

// value at row position idx (any lane), broadcast to all lanes
#define PICK(dst, idx)                                            \
  {                                                               \
    const int _o = (idx) / E;                                     \
    const int _jj = (idx) - _o * E;                               \
    int _r = 0;                                                   \
    for (int _j = 0; _j < E; _j++)                                \
      _r = (lane == _o && _j == _jj) ? (int)v[_j] : _r;           \
    dst = (ushort)simd_max(_r);                                   \
  }

kernel void tri_sg(device const ushort* gaps [[buffer(0)]],
                   device const long* offs [[buffer(1)]],
                   device const int* lens [[buffer(2)]],
                   device int* outFull [[buffer(3)]],
                   constant Params& P [[buffer(4)]],
                   uint tgi [[threadgroup_position_in_grid]],
                   uint lane_u [[thread_index_in_simdgroup]],
                   uint sgi [[simdgroup_index_in_threadgroup]]) {
  threadgroup ushort carryT[SGN][KMAX + 1];
  threadgroup int lastbadT[SGN][KMAX + 1];
  threadgroup ushort scrT[SGN][KMAX + 1];

  const int s = (int)tgi * SGN + (int)sgi;
  if (s >= P.nslices) return;  // whole SIMD group leaves together
  const int lane = (int)lane_u;
  const int K = P.K;
  const long S = (long)lens[s];
  device const ushort* g = gaps + offs[s];
  const int NEG = -1073741824;

  for (int i = lane; i <= K; i += 32) lastbadT[sgi][i] = NEG;
  simdgroup_barrier(mem_flags::mem_threadgroup);
  int full = 0;
  ushort v[E];

  // ---- initial triangle on the first K row-1 values; row k has K+1-k entries
  for (int j = 0; j < E; j++) {
    const int idx = lane * E + j;
    v[j] = idx < K ? g[idx] : (ushort)0;
  }
  int len = K;
  for (int k = 1; k <= K; k++) {
    if (k > 1) {
      const ushort right = (ushort)simd_shuffle_down((int)v[0], (ushort)1);
      for (int j = 0; j < E - 1; j++) v[j] = ad(v[j], v[j + 1]);
      v[E - 1] = ad(v[E - 1], right);
      len--;
    }
    int lb = -1, cnt = 0;
    for (int j = 0; j < E; j++) {
      const int idx = lane * E + j;
      if (idx < len && v[j] > 2) { lb = idx; if ((long)idx < S) cnt = 1; }
    }
    lb = simd_max(lb);
    cnt = simd_max(cnt);
    if (cnt != 0 && k > full) full = k;
    ushort last;
    PICK(last, len - 1);
    if (lane == 0) {
      if (lb >= 0 && lb > lastbadT[sgi][k]) lastbadT[sgi][k] = lb;
      carryT[sgi][k] = last;
    }
  }
  simdgroup_barrier(mem_flags::mem_threadgroup);

  // ---- stream the rest of the slice in blocks of BLK row-1 values
  const long total1 = S + K - 1;
  long C0 = K;
  while (C0 < total1) {
    const long rem = total1 - C0;
    const int L = rem < (long)BLK ? (int)rem : BLK;
    const long Pp = C0 + 1;
    int lb = -1, cnt = 0;
    {
      const long c0 = Pp - 1;
      for (int j = 0; j < E; j++) {
        const int idx = lane * E + j;
        const ushort x = idx < L ? g[C0 + idx] : (ushort)0;
        v[j] = x;
        if (idx < L && x > 2) { lb = idx; if (c0 + idx < S) cnt = 1; }
      }
    }
    int k = 1;
    while (true) {
      lb = simd_max(lb);
      cnt = simd_max(cnt);
      int lbk = lastbadT[sgi][k];
      if (lb >= 0) {
        const long col = (Pp - k) + lb;
        if (col > (long)lbk) lbk = (int)col;
      }
      if (cnt != 0 && k > full) full = k;
      const bool quiet = (L >= K + 1) && (k < K) && ((long)lbk < Pp - K);
      ushort lastv;
      if (L == BLK) {
        lastv = (ushort)simd_shuffle((int)v[E - 1], (ushort)31);
      } else {
        PICK(lastv, L - 1);
      }
      const ushort cprev = carryT[sgi][k];
      simdgroup_barrier(mem_flags::mem_threadgroup);
      if (lane == 0) {
        lastbadT[sgi][k] = lbk;
        carryT[sgi][k] = lastv;
      }
      simdgroup_barrier(mem_flags::mem_threadgroup);
      if (k == K || quiet) {
        if (quiet) {
          // rows k+1..K are 0/2-only here; carry of row k+t = XOR over i subset of t
          const int m = K - k;
          const int lo = L - 1 - m;
          for (int j = 0; j < E; j++) {
            const int idx = lane * E + j;
            if (idx >= lo && idx < L) scrT[sgi][idx - lo] = v[j];
          }
          simdgroup_barrier(mem_flags::mem_threadgroup);
          for (int t = 1 + lane; t <= m; t += 32) {
            ushort x = 0;
            int i = t;
            while (true) {
              x = (ushort)(x ^ scrT[sgi][m - t + i]);
              if (i == 0) break;
              i = (i - 1) & t;
            }
            carryT[sgi][k + t] = x;
          }
          simdgroup_barrier(mem_flags::mem_threadgroup);
        }
        break;
      }
      // row k+1 from row k (in place, right to left)
      ushort left = (ushort)simd_shuffle_up((int)v[E - 1], (ushort)1);
      if (lane == 0) left = cprev;
      for (int j = E - 1; j >= 1; j--) v[j] = ad(v[j - 1], v[j]);
      v[0] = ad(left, v[0]);
      const long c1 = Pp - (k + 1);
      lb = -1;
      cnt = 0;
      for (int j = 0; j < E; j++) {
        const int idx = lane * E + j;
        if (idx < L && v[j] > 2) { lb = idx; if (c1 + idx < S) cnt = 1; }
      }
      k++;
    }
    C0 += L;
  }
  if (lane == 0) outFull[s] = full;
}
