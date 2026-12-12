# A403256 – permutations with distinct sums and distinct products

[A403256](https://oeis.org/A403256) (Vladeta Jovovic, Dec 2026): the number of permutations p of
1 … n such that the n sums i + p(i) are all different and the n products i · p(i) are all different.
It is like counting n-queens placements, with "no two on the same anti-diagonal" plus a condition on
products. The entry gives a(0) … a(16).

## Status

Code ready and tested; the AWS run (see [`../aws`](../aws)) has not been started yet. Planned:
n = 15 and 16 again as a check, then n = 17 … 20 (n = 17 also without the symmetry as a cross-check).

## Method

Depth-first search over p(1), p(2), …, p(n), keeping the used values and sums as bitmasks and the
used products in a byte table. Among the row orders tried, the natural order 1, 2, …, n gave the
smallest search tree.

**Symmetry.** p and its inverse have the same pairs (i, p(i)) with the coordinates swapped, so either
both are counted or neither. With v = p(1) and j = p⁻¹(1) (the row that receives the value 1):
v = 1 or j = v counts once, j > v counts twice (for p and p⁻¹, which has j < v), and j < v is skipped.
This cuts the search roughly in half (n = 14: 0.85 × 10⁹ nodes instead of 1.48 × 10⁹).

The search is split into tasks by p(1), p(2), p(3) (and p(4) for n ≥ 19), logged as they finish, so a
run can be stopped and resumed ([`tasklog.hpp`](tasklog.hpp)).

## Checks

- `./a403256 selftest` reproduces a(1) … a(13) (and up to a(16) with `selftest 16`); for n ≤ 10 it
  also compares with a plain search written separately.
- `./a403256 plain N` counts without the symmetry; the AWS queue runs it for n = 17 to cross-check.

## Running

```
g++ -O3 -std=c++17 -march=native -pthread -o a403256 a403256.cpp    # -mcpu=native on ARM
./a403256 selftest
./a403256 run 17          # resumable; ./a403256 status 17 shows progress
```

The search tree grows about 10× per step of n. About 1.2 × 10⁸ nodes per second per core, so on 192
cores: n = 17 under a minute, n = 18 about 7 minutes, n = 19 about 1.2 hours, n = 20 about 13 hours.
n = 17 and 18 are also comfortable on a laptop.
