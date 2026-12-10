# A402424 – Gilbreath's triangle of prime gaps

[OEIS A402424](https://oeis.org/A402424): smallest k such that the k-th and all later rows of
the triangle of iterated absolute differences of the first n prime gaps contain no entry
exceeding 2 (row 0 is the row of the n gaps itself).

The OEIS entry lists a(1..92). This folder extends it to **a(1..10^6)**.

## Method

Adding the (n+1)-th prime gap adds exactly one entry to the end of every row of the triangle.
So the program keeps only the last entry of each row:

```
new[0]   = g_(n+1)
new[j+1] = |new[j] - old[j]|
```

and a(n) = 1 + (the deepest row that has ever held an entry > 2), or 0 if no row has. That row
index never decreases, because entries are only ever added. Computing a(1..N) therefore takes
about N²/2 subtractions and N × 2 bytes of memory: N = 10^5 takes 4 seconds and N = 10^6 about
7 minutes on one core.

```
g++ -O3 -march=native -o a402424 a402424.cpp    # -mcpu=native on Apple Silicon
./a402424 10000 b402424.txt
```

## Checks

- a(1..92) agree with every term in the OEIS entry.
- a(n) increases exactly 18 times for n ≤ 1000, as the entry's comments say.
- a(10^6) = 146, as the entry's comments say.
- The first 10^5 terms come out identical whether the run stops at 10^5 or goes on to 10^6.

## Relation to A000232 and A393110

**a(n) = max{ m : A000232(m) + m ≤ n }, or 0 if there is no such m.**

[A000232](https://oeis.org/A000232)(m) is the position (counting from 0) of the first entry bigger
than 2 in the m-th row of differences of the primes. That row is row m − 1 of the gap triangle,
and the entry at position i of it uses gaps i … i + m − 1. So row m − 1 of the triangle of the
first n gaps contains an entry bigger than 2 exactly when A000232(m) + m ≤ n, and a(n), being one
more than the deepest such row, is the largest m with A000232(m) + m ≤ n.

Checked for every n ≤ 10^6 against the A000232 b-file (terms 1…150): no exceptions. For example
A000232(146) = 733576 gives the last jump in this range, a(733722) = 146, and A000232(147) = 1094274
says a(n) stays 146 until n = 1094421. Since the A000232 b-file reaches m = 968, this determines
every a(n) up to about 5 × 10^13.

**a(π(10^k) − 1) = A393110(k) − 1.** The triangle of the first n gaps is the Gilbreath triangle of
the first n + 1 primes without its top row, so a(n) = G(n + 1) − 1, where G is the Gilbreath depth.
Checked for k = 2…7:

| k | π(10^k) − 1 | a | A393110(k) |
|---|---|---|---|
| 2 | 24 | 4 | 5 |
| 3 | 167 | 14 | 15 |
| 4 | 1228 | 34 | 35 |
| 5 | 9591 | 64 | 65 |
| 6 | 78497 | 94 | 95 |
| 7 | 664578 | 134 | 135 |

## Files

| | |
|---|---|
| `a402424.cpp` | the program |
| `b402424.txt` | a(1..10000), in OEIS b-file format, for submission |
| `a402424_1e6.txt.gz` | a(1..10^6), same format |
| `changes.txt` | a(1), then every n ≤ 10^6 at which a(n) changes (57 of them): a compact form of the whole list. The last change is a(733722) = 146 |
