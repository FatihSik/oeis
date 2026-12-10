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

## Files

| | |
|---|---|
| `a402424.cpp` | the program |
| `b402424.txt` | a(1..10000), in OEIS b-file format, for submission |
| `a402424_1e6.txt.gz` | a(1..10^6), same format |
| `changes.txt` | a(1), then every n ≤ 10^6 at which a(n) changes (57 of them): a compact form of the whole list. The last change is a(733722) = 146 |
