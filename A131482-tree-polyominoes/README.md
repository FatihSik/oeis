# A131482: tree-shaped polyominoes

[A131482](https://oeis.org/A131482): the number of free n-celled polyominoes whose cells, joined when
they share an edge, form a tree. The entry has a(1) … a(24) (a(18)–a(24) by John Mason, 2021).
Run 4 on AWS (see [`../aws`](../aws)) aims at a(25) and a(26).

## Method

`polytree.c` is the program used for A401400–A401403 ([`../A401400-tetromino-avoiding-polyominoes`](../A401400-tetromino-avoiding-polyominoes))
with one more pattern, `tree`: Redelmeier's algorithm for fixed polyominoes, adding a cell only if
exactly one of its four neighbours is already occupied. A new cell touching two occupied cells closes a
cycle (those two are already connected), and removing cells in reverse order keeps a tree a tree, so
the search visits exactly the tree-shaped polyominoes. Free counts come from Burnside's lemma over the
8 symmetries of the square (the program warns if the sum is not divisible by 8).

    cc -O3 -pthread -o polytree polytree.c
    ./polytree tree 25 192 11      # pattern, N, threads, cut depth for the parallel split
    python3 check.py 8 20          # threads, largest n checked against A131482

## Checks

- With no restriction the program reproduces A001168 (fixed) and A000105 (free) for n ≤ 14.
- The tree-shaped free counts match A131482 for n ≤ 20 (n ≤ 19 on the laptop, n ≤ 20 on AWS before
  the long run).
- For n ≤ 9, an independent Python enumeration of all fixed polyominoes, testing the tree property
  directly (n cells with exactly n − 1 adjacent pairs), gives the same fixed counts.

## Results (Dec 2026)

Run 4 on AWS (Dec 18 2026, 192 Graviton4 cores, 46 minutes; [`results-aws-run4.txt`](results-aws-run4.txt),
columns: n, fixed, free, then the counts fixed by each of the 7 non-identity symmetries):

**a(25) = 555568899089** (fixed tree-shaped polyominoes with 25 cells: 4444545298879).

All 24 published terms are reproduced, and for every n the Burnside sum (fixed count plus the 7 symmetry
counts) is exactly 8 times the free count. The run stopped before n = 26.
