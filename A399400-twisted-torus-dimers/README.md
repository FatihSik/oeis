# A399400: perfect matchings of the k-twisted 2n × 2n torus

[A399400](https://oeis.org/A399400) is the triangle T(n, k), 0 ≤ k ≤ n: the number of perfect
matchings (domino tilings) of the k-twisted 2n × 2n torus grid graph. With N = 2n the vertices are
(i, j), i, j in Z/N; the edges are {(i, j), (i+1, j)} for all i, j, {(i, j), (i, j+1)} for j < N−1,
and the twisted seam {(i, N−1), (i+k, 0)}. Multiple edges (n = 1) are counted separately. The graph
definition is the one in [A399398](https://oeis.org/A399398).

The entry had rows 0 … 4 and T(5, 0). This folder computes **rows 0 … 24** (325 terms).

## Method

Kasteleyn's method for graphs on the torus. The grid is oriented so that every square face away
from the seams has an odd number of clockwise edges (all horizontal edges point right, vertical
edges alternate direction by column). The edges crossing the horizontal cut get the sign x and those
crossing the twisted seam get the sign y, x, y = ±1. The horizontal cut has to be a closed curve on
the twisted torus, so it also crosses the k seam edges with i + k ≥ N, and those carry both signs.
The number of perfect matchings is

    T(n, k) = (1/2) | −P(+,+) + P(+,−) + P(−,+) + P(−,−) |,

where P(x, y) are the four Pfaffians. The Pfaffians are computed exactly, modulo primes just below
2^30 and recombined by the Chinese remainder theorem; by Hadamard's inequality |P| ≤ 2^(N²/2), and
the program uses enough primes to cover that bound with a margin.

- `a399400.py`: builds the matrices, combines the Pfaffians, runs the self-test.
  `python3 a399400.py selftest`, `python3 a399400.py row n`.
- `pf.c`: the Pfaffian elimination in C (used for N ≥ 8). Build: `gcc -O3 -march=native -o pf pf.c`.
- `tm.c`: an independent transfer-matrix count (row by row, state = vertices matched upward), for
  checking. Build: `gcc -O3 -march=native -o tm tm.c`; run `./tm N k`.

The sign rule is not assumed. The self-test finds, by brute force on the multigraphs for
n = 1 … 3, every sign vector e with |Σ e·P| = 2·count; only (−,+,+,+) and (+,+,+,+) (up to overall
sign) fit every case, and the program uses the first, which is Kasteleyn's rule for the torus.
In every case checked (all k, n ≤ 17) P(+,+) = 0, so the two candidate rules give the same values
anyway.

## Checks

- The Pfaffian routine agrees with the definition on 200 random small skew-symmetric matrices.
- Brute-force matching counts for n = 1 … 3 (all k) agree with the published terms.
- All 16 published terms (rows 0 … 4 and T(5, 0)) are reproduced.
- The C Pfaffians equal the numpy Pfaffians for N = 4, 6, 8, 10 and every k.
- The transfer-matrix program `tm.c`, which shares no code with the Pfaffian method, gives the same
  values for all of rows 2 … 7 (rows 6 and 7 are new).
- The k = 0 column (the untwisted torus) agrees with the b-file of
  [A335586](https://oeis.org/A335586), domino tilings of the 2n × 2n torus, for every n ≤ 24.
- Rows 5 … 17 were computed twice, on two different machines, with identical output.

## Results

`b399400.txt`: T(n, k) for rows n = 0 … 24, in OEIS b-file format (index = n(n+1)/2 + k, from 0).

Row 5: 11203604497408, 7837264345926, 11135380041128, 7877265213126, 11045572693928, 7902001927776.

Row 6: 4161957566985310208, 2907566894658744002, 4146618452272120580, 2918412702602097416,
4119112590221156624, 2929258510501646018, 4106340084995968064.

Run time: rows up to 16 take seconds to minutes; row 24 (a 2304 × 2304 matrix, 4 Pfaffians modulo
41 primes for each of 25 values of k) about an hour on one core of a laptop.
