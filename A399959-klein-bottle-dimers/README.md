# A399959 – domino tilings of a grid on the Klein bottle

[A399959](https://oeis.org/A399959) (Jean Lauro Muller, Oct 2026): T(m, n) is the number of perfect
matchings (domino tilings) of the m × 2n grid graph embedded on the Klein bottle, m ≥ 2, n ≥ 1, read
by antidiagonals. The entry has 27 terms: antidiagonals 1 … 6 and the first six of antidiagonal 7.

## Status

Code ready and tested; the AWS run (see [`../aws`](../aws)) has not been started yet. Planned:
antidiagonals 7 … 20, i.e. 183 new terms, written as a b-file (`b399959.txt`).

## The graph

Rows r = 0 … m − 1, columns c = 0 … 2n − 1. Each column is a cycle (r, c) – (r + 1 mod m, c) (for
m = 2 both edges between the two rows are kept, as the published values require); neighbouring
columns are joined row by row, and the last column is joined to the first with a twist:
(r, 2n − 1) – (m − 1 − r, 0).

## Method

Transfer matrix along the columns. The state entering a column is the set of rows already matched
from the left; the column passes a set of horizontal edges on to the next column, and its remaining
rows are covered by vertical edges (counted by the perfect matchings of the cycle on those rows).
After 2n columns the outgoing set, reflected by the twist, must equal the starting set:

> T(m, n) = Σ_S (T²ⁿ)[S][reflect(S)]

Each starting set S is an independent run. For each set of free rows, the possible next states are
listed once (about 2.4ᵐ entries in all), so a column step costs about 2.4ᵐ multiply-adds. Everything
is exact 128-bit arithmetic with overflow checks (the values stay far below 2¹²⁸ up to antidiagonal
about 22).

Runs are split into tasks (one per width m and block of starting sets) and logged as they finish
([`tasklog.hpp`](tasklog.hpp)).

## Checks

`./klein selftest` reproduces all 27 published terms. Running antidiagonal 7 re-derives six of them
inside the real run as well.

## Running

```
g++ -O3 -std=c++17 -march=native -pthread -o klein klein.cpp     # -mcpu=native on ARM
./klein selftest
./klein run 8            # antidiagonal 8: T(2,8), T(3,7), …, T(9,1); resumable
./klein bfile 20 > b399959.txt
```

The cost is dominated by the widest m on each antidiagonal: about 30 core-seconds for m = 16, 10
core-minutes for m = 18 and 6 core-hours for m = 20, so antidiagonals up to 18 take minutes on 192
cores and up to 20 about an hour.
