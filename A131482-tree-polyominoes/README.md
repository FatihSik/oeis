# A131482: tree-shaped polyominoes

[A131482](https://oeis.org/A131482): the number of free n-celled polyominoes whose cells, joined when
they share an edge, form a tree. The entry has a(1) … a(24) (a(18)–a(24) by John Mason, 2021).
New here: a(25) from a full enumeration on AWS (see [`../aws`](../aws)), and a(26) … a(44) from the
published fixed counts plus a count of the symmetric polyominoes ([`b131482.txt`](b131482.txt)).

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

## a(26) and a(27) without a full enumeration

By Burnside's lemma the free count needs the fixed count and the numbers of polyominoes invariant under
each symmetry. The fixed counts are published in [A066158](https://oeis.org/A066158) (I. Jensen; the
entry notes that Aleksandrowicz and Barequet confirmed the first 27 terms in 2011), and the fixed count
of run 4 for n = 25 agrees with it. The symmetric ones are few, and `symtree.c` counts them directly by
growing each polyomino from its centre or axis, one whole orbit at a time (the reasoning is in the
comment at the top of the program).

    cc -O3 -o symtree symtree.c
    ./symtree 27                   # under a second; columns: n R90 R180 V D fixed free

**a(26) = 2028684021722, a(27) = 7418460257624** ([`results-symtree.txt`](results-symtree.txt)).

For n ≤ 25 all the symmetry counts equal those of the full enumeration by `polytree.c`, and the Burnside
sum is divisible by 8 for every n ≤ 27. The fixed counts for n = 26 and 27 are taken from A066158, not
recomputed here.

## Up to n = 44

The b-file of A066158 gives Jensen's fixed counts up to n = 44. `symtree_mt.c` is a multithreaded version
of `symtree.c` that reaches the same n:

    cc -O3 -mcpu=native -pthread -o symtree_mt symtree_mt.c
    ./symtree_mt                   # about 11 minutes on all cores of an M5 Pro MacBook Pro (Dec 30 2026)

It writes [`results-symtree-mt.txt`](results-symtree-mt.txt) (columns as above) and
[`b131482.txt`](b131482.txt), n = 1 … 44. **a(44) = 32196397805315037971296.**

Checks: the symmetry counts equal those of `polytree.c` for n ≤ 25 and those of `symtree.c` for n ≤ 34; the
run is repeated in stages (n ≤ 36, 40, 44) that must agree with each other; the Burnside sum is divisible
by 8 for every n ≤ 44. The fixed counts are taken from A066158 throughout. For n ≤ 27 they were confirmed by
Aleksandrowicz and Barequet; for n = 28 … 44 they rest on Jensen's computation alone.
