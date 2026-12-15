# A401400–A401403: polyominoes that avoid a tetromino

These four sequences count free n-celled polyominoes that do not contain a copy (any rotation or
reflection) of one tetromino. They are rows 7–10 of the array [A401398](https://oeis.org/A401398).

| Sequence | Forbidden tetromino | Published terms | Extended here to | New terms | Time for the last run |
|---|---|---|---|---|---|
| [A401400](https://oeis.org/A401400) | square (O) | n = 1 … 18 | n = 23 | 5 | 1980 s |
| [A401401](https://oeis.org/A401401) | T | n = 1 … 21 | n = 30 | 9 | 1289 s |
| [A401402](https://oeis.org/A401402) | skew (S/Z) | n = 1 … 18 | n = 25 | 7 | 610 s |
| [A401403](https://oeis.org/A401403) | straight (I) | n = 1 … 20 | n = 28 | 8 | 1030 s |

The runs used 9 threads on a MacBook Pro (Apple M5 Pro), about 3 hours in total.

## New terms

    A401400  n = 19..23:  249201489, 901623250, 3270055563, 11886072252, 43290355457
    A401401  n = 22..30:  9880223, 23214728, 54400607, 127687369, 299002507, 701171557,
                          1640835331, 3844724417, 8991833132
    A401402  n = 19..25:  12157605, 36467037, 109662988, 330481856, 997970799, 3019061356,
                          9148685817
    A401403  n = 21..28:  17235720, 45240383, 118984772, 313476156, 827254213, 2186370881,
                          5786599806, 15335172537

## Method

`polyavoid.c` runs Redelmeier's algorithm for fixed polyominoes. Containing a copy of the tetromino
is monotone: every polyomino grown from one that contains a copy also contains it. So when adding a
cell would complete a copy, that cell is skipped together with its whole subtree, and the search only
visits pattern-free polyominoes. The test is local: for the new cell, every placement of the
tetromino (all 8 images, every choice of which of its cells is the new one) is checked against the
occupied cells.

Free polyominoes are counted with Burnside's lemma over the 8 symmetries of the square. For each
fixed polyomino reached, the program records which symmetries map it to a translate of itself, and
free(n) = (fixed(n) + the sum over the 7 other symmetries of the number of invariant polyominoes) / 8.
The program prints a warning if this sum is not divisible by 8.

The search tree is cut at size K = 10 and the subtrees rooted there are dealt round-robin to the
threads.

    cc -O3 -pthread -o polyavoid polyavoid.c
    ./polyavoid T 30 9 10        # pattern (none | O | T | S | I), N, threads, K
    ./run.sh                     # build, self-test, then about 3 hours on half the cores

Output lines are `n fixed free  sym: g1 … g7`, where g1 … g7 are the numbers of fixed n-ominoes
invariant under the 7 non-identity symmetries.

## Checks

`check.py` runs before every computation:

- With no forbidden pattern, the fixed and free counts for n = 1 … 14 match
  [A001168](https://oeis.org/A001168) and [A000105](https://oeis.org/A000105).
- All published terms of the four sequences (77 terms) are reproduced.
- For n ≤ 9, an independent Python program generates all fixed polyominoes by brute force and tests
  containment directly; its fixed counts agree with the C program for all four patterns.

In addition:

- The Burnside sum was divisible by 8 at every n in every run (no warnings).
- `run.sh` runs N = published + 1, published + 2, …, and each run recomputes every smaller n. All
  the runs agree on every term they share.

## Files

- `polyavoid.c`: the enumeration program; `check.py`: the self-test; `run.sh`: the driver used for the
  run.
- `A401400-n23.txt`, `A401401-n30.txt`, `A401402-n25.txt`, `A401403-n28.txt`: the output of the
  largest run for each sequence (fixed counts, free counts and symmetry counts for every n). `run.sh`
  writes these to a `results/` folder.
