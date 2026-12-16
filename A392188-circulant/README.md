# Circulant matrices with permuted rows: extremal determinants and permanents

Take an n × n circulant matrix whose first row is a permutation of 1 … n (or of 0 … n − 1); each
later row is the row above shifted one place to the right. Ten OEIS entries ask for the largest or
smallest determinant or permanent of such matrices:

| | rows from 1 … n | rows from 0 … n − 1 |
|---|---|---|
| max determinant | [A328030](https://oeis.org/A328030) (to n = 15) | [A392190](https://oeis.org/A392190) (to n = 12) |
| min determinant | [A392187](https://oeis.org/A392187) (to n = 14) | [A392191](https://oeis.org/A392191) (to n = 13) |
| min \|determinant\| > 0 | [A309257](https://oeis.org/A309257) (to n = 15) | [A392338](https://oeis.org/A392338) (to n = 13) |
| max permanent | [A392188](https://oeis.org/A392188) (to n = 11) | [A392192](https://oeis.org/A392192) (to n = 11) |
| min permanent | [A392189](https://oeis.org/A392189) (to n = 11) | [A392193](https://oeis.org/A392193) (to n = 11) |

`circ.cpp` computes all ten in one program: determinants to n = 19, permanents to n = 15. It also lists
every maximising determinant class, which gives the first rows of [A328029](https://oeis.org/A328029).

## Status

- Run 2 (Dec 12–14 2026): determinants n = 14–18 and permanents n = 12–15, in
  [`results-aws.txt`](results-aws.txt). Submitted to the OEIS from Dec 14 2026, including the
  correction of A328030(15) below.
- Run 3 (Dec 14–16 2026): determinants n = 13–19 with every maximising class, in
  [`results-aws-run3.txt`](results-aws-run3.txt). New: the n = 19 terms of all six determinant
  sequences, and A328029 rows for n = 16–19 (from `a328029.py`). n = 14–18 agree with run 2, and every
  value that overlaps a published term agrees with the OEIS. `verify.py` passes for n = 13–19.
  (On the machine `verify.py` stopped at the `a328029` lines that share `results.txt`; it now skips
  them. The run was interrupted once by a spot stop and resumed from its task log.)

## Method

Write the first row as a₀ … aₙ₋₁ (a permutation of 0 … n − 1), f(x) = Σ aₖ xᵏ and w = e^(2πi/n).

**Symmetry.** Replacing aₖ by a₍ᵤₖ₊ₛ₎ (u a unit mod n, s any shift) permutes rows and columns, so the
permanent is unchanged and the determinant changes at most in sign. These n·φ(n) maps act freely on
the rows, and every orbit has exactly one row with a₀ = 0 and a₁ smaller than every aₚ at a unit
position p > 1. Only these (n − 1)!/φ(n) rows are evaluated (the program checks the count).

**Determinants.** det = f(1) · R with R = ∏_{j=1}^{n−1} f(wʲ). Adding 1 to every entry changes only
the eigenvalue f(1) (from n(n − 1)/2 to n(n + 1)/2), so a single search over R gives both families:

> det(rows from 1 … n) = det(rows from 0 … n − 1) · (n + 1)/(n − 1)

For odd n, R = ∏ |f(wʲ)|² ≥ 0; for even n a shift by one flips the sign of R, so min det = −max det.
The search evaluates the |f(wʲ)| in floating point, incrementally along the depth-first search,
with rigorous error bounds; only rows whose bounds could beat the best value so far (a tiny
fraction) are evaluated exactly: R modulo two 63-bit primes p ≡ 1 (mod n) combined by the Chinese
remainder theorem. Singular matrices are recognised exactly (f(−1) = 0, or the cyclotomic polynomial
Φ_d divides f mod (x^d − 1)).

**Permanents.** Ryser's formula, using that rotating a column set rotates the row sums: only column
sets containing column 0 are needed, weighted n/|S|. The row sums sit in one 16-byte vector, so a
Gray-code step is one vector addition, and the product of the 16 bytes is taken exactly with widening
multiplies (8 × 16-bit, 4 × 32-bit, 2 × 64-bit, one 64 × 64 → 128-bit).

Both searches are split into tasks (by a₁ … a₄); each finished task is logged at once, so a run can
be stopped and resumed at any time ([`tasklog.hpp`](tasklog.hpp)).

## Checks

- `./circ selftest` also checks the counting of maximising classes: for n = 3 … 10 it evaluates every
  row with a₀ = 0 by brute force and confirms that the number of rows reaching the maximum is φ(n) times
  the number of classes reported.
- `./circ selftest` reproduces every published term of all ten sequences up to n = 13 (determinants)
  and n = 11 (permanents), checks the number of rows evaluated, and compares the exact-determinant,
  singularity and fast-permanent routines with plain Bareiss elimination and plain Ryser on random rows.
- The AWS queue first re-derives the published n = 14 determinant terms (A328030, A392187, A309257)
  before the new ones.
- `verify.py` rebuilds every reported matrix and recomputes its determinant and permanent with exact
  Python integers.
- `circ_check.cpp` is a second, deliberately simple determinant search sharing no code with `circ.cpp`:
  rows from 1 … n with n first, the multiplier symmetry applied by explicitly comparing every image,
  and every determinant computed exactly by Gaussian elimination modulo four primes (no floating
  point, no screening). It reproduces all published terms up to n = 12 and re-runs n = 14 and 15 on AWS.

## Correction: A328030(15)

The entry gives a(15) = 26173529641406219400, but the circulant matrix with first row
1, 2, 10, 8, 14, 4, 12, 6, 7, 15, 11, 3, 13, 9, 5 (which is row 15 of the companion entry
[A328029](https://oeis.org/A328029), the maximising first rows) has determinant
**26217887820341243400**, larger than the published value. This was checked with four independent exact
methods (rational Gaussian elimination, Berkowitz's division-free algorithm, the resultant
Res(x¹⁵ − 1, f(x)), and elimination modulo five primes with the Chinese remainder theorem). Our exhaustive
search finds the same matrix and value as the maximum, so a(15) = 26217887820341243400.

## All maximising classes and A328029

[A328029](https://oeis.org/A328029) lists, for each n, the lexicographically earliest first row
(a permutation of 1 … n) whose circulant matrix has the maximum determinant A328030(n). The search
alone does not give it: it evaluates one row per class, and several classes can reach exactly the same
maximum. Complementing every entry (c → n − 1 − c) negates f(wʲ) for j > 0, so it keeps |R| and maps
a maximising class to another one; and there can also be ties that no symmetry explains (n = 10 and
n = 12 each have 4 maximising classes, two complementary pairs).

So `./circ det N` counts every class whose |R| equals the maximum (`maxclasses`) and lists them
(`wmaxall`, up to 64). [`a328029.py`](a328029.py) builds every row of these classes and of their
complements, keeps those whose determinant (exact, Bareiss) equals A328030(n) – for even n only half of
them have the right sign – and prints the smallest. It reproduces the A328029 b-file rows for
n = 9 … 15.

## Observations (proved above, not yet in the entries)

- A392190(n) = (n − 1)/(n + 1) · A328030(n), A392191(n) = (n − 1)/(n + 1) · A392187(n) and
  A392338(n) = (n − 1)/(n + 1) · A309257(n) for n ≥ 2. So the published A328030 and A309257 already
  give A392190(13 … 15), A392191(14) and A392338(14 … 15).

## Running

```
g++ -O3 -std=c++17 -march=native -pthread -o circ circ.cpp     # -mcpu=native on ARM
./circ selftest
./circ det 16            # resumable; ./circ status det 16 shows progress
./circ perm 13
python3 verify.py        # checks results.txt
python3 a328029.py       # A328029 rows from the det lines of results.txt
```

Speed (one x86 core in testing): determinants about 50 ns per row (n = 14: 1.04 × 10⁹ rows),
permanents about 5 ns per column set per matrix. Estimated on 192 Graviton4 cores: det n = 17 a few
minutes, n = 18 about 5 hours; perm n = 14 a few minutes, n = 15 about 2.5 hours. Measured in run 2:
det n = 18 took 6.9 hours on 192 cores, so n = 19 ((18)!/18 = 17! rows) should take about 40 hours.
