# A071104 and A071103: Propp's Problem 29 (Aztec rectangles with extra edges)

James Propp's "Enumeration of matchings: problems and progress" (1999), Problem 29, asks for the
pattern in the number of perfect matchings of Aztec rectangles with extra edges between vertices of
the majority colour:

- [A071104](https://oeis.org/A071104): the holey 2n−1 × 2n Aztec rectangle (central vertex removed),
  Propp's Figure 13. The entry had a(1) … a(5).
- [A071103](https://oeis.org/A071103): the n × n+2 Aztec rectangle, Propp's Figure 12. The entry had
  a(1) … a(11).

The graph definitions are the ones in Andrew Howroyd's comments on the two entries:

- A071104: vertices (x, y) ≠ (0, 0) with |x| ≤ k, |y| ≤ k, |x+y| ≤ k, |x−y| ≤ k+1, k = 2n+1;
  unit horizontal and vertical edges, and diagonal edges (|Δx| = |Δy| = 1) at vertices with x+y odd.
- A071103: 0 ≤ x, y ≤ 2n+1, n+1 ≤ x+y ≤ 3n+1, |y−x| ≤ n+2; diagonal edges at vertices with
  x+y+n odd.

This folder computes **A071104 for n = 1 … 39** and **A071103 for n = 1 … 72** (terms up to about
1000 digits, the b-file limit).

## Method

Both graphs are planar: every unit square gets at most one diagonal. `aztec.py` builds the graph,
finds the faces of the straight-line embedding, and builds a Kasteleyn orientation (every bounded face,
including the hole, has an odd number of clockwise edges) from a spanning tree by peeling faces one at
a time. The number of perfect matchings is then |Pf| of the signed skew adjacency matrix. `pfb.c`
computes the Pfaffian modulo primes below 2^30 by banded skew elimination (vertices numbered row by
row), and the result is recombined by the Chinese remainder theorem, using enough primes to exceed
Hadamard's bound |Pf| ≤ ∏ deg(v)^(1/4).

    gcc -O3 -march=native -o pfb pfb.c
    python3 aztec.py selftest
    python3 aztec.py terms A071104 1 39

The whole table takes about a minute for A071104 and two minutes for A071103 on a laptop.

## Checks

- Vertex count 8n² + 16n + 6 (A071104) and edge count 6n² + 12n + 1 (A071103) as stated in the
  entries.
- Brute-force matching counts agree for A071104 n = 1 and A071103 n = 1 … 3.
- All 16 published terms (A071104 a(1) … a(5), A071103 a(1) … a(11)) are reproduced.
- Every term was computed a second time with the vertices numbered column by column instead of row by
  row (a different elimination order) and a different set of primes (below 2^29), with identical
  results (`recheck.py`).

## Observations

Propp's paper lists the first values in factored form (2^6·7, 2^9·3^2·13·17, 2^23·5^3·31, …), all
products of small primes, which suggests a product formula. The new terms do not continue this:
A071104(6) has the prime factor 26041, A071104(7) has 472391, and A071103(12) has 678061. So whatever
the pattern asked for in Problem 29 is, it is not a product of small factors for all n.

## Files

- `b071104.txt` (n = 1 … 39): the A071104 b-file. The A071103 b-file (n = 1 … 72) will be added
  here when it is submitted.
- `aztec.py`, `pfb.c`: the programs; `recheck.py`: the second run.
