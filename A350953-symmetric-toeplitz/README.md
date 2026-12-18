# Symmetric Toeplitz matrices: extremal determinants and permanents (37 OEIS sequences)

Stefano Spezia's sequences on the n × n symmetric Toeplitz matrix T(r) with entry r_|i−j| at (i, j),
where the first row r = (r_0, …, r_{n−1}) runs over all arrangements of a fixed set of values.
`stoep` covers all of them in one program:

| Value set (`stoep` name) | min det | max det | max \|det\| | min \|det\| ≠ 0 | min perm | max perm |
|---|---|---|---|---|---|---|
| 1 … n (`int1`) | [A350953](https://oeis.org/A350953) | [A350954](https://oeis.org/A350954) | | [A356865](https://oeis.org/A356865) | [A351019](https://oeis.org/A351019) | [A351020](https://oeis.org/A351020) |
| first n primes (`prime`) | [A350955](https://oeis.org/A350955) | [A350956](https://oeis.org/A350956) | | [A348891](https://oeis.org/A348891) | [A351021](https://oeis.org/A351021) | [A351022](https://oeis.org/A351022) |
| 0 … n−1 (`int0`) | [A358323](https://oeis.org/A358323) | [A358324](https://oeis.org/A358324) | | [A358325](https://oeis.org/A358325) | [A358326](https://oeis.org/A358326) | [A358327](https://oeis.org/A358327) |
| 1 on the diagonal, 1 … n−1 off it (`d1int`) | [A374239](https://oeis.org/A374239) | [A374240](https://oeis.org/A374240) | [A374241](https://oeis.org/A374241) | [A374242](https://oeis.org/A374242) | | [A374278](https://oeis.org/A374278) |
| 0 on the diagonal, 1 … n−1 off it (`d0int`) | [A374279](https://oeis.org/A374279) | [A374280](https://oeis.org/A374280) | [A374281](https://oeis.org/A374281) | [A374282](https://oeis.org/A374282) | | [A374283](https://oeis.org/A374283) |
| 1 on the diagonal, first n−1 primes off it (`d1prime`) | [A374340](https://oeis.org/A374340) | [A374341](https://oeis.org/A374341) | [A374342](https://oeis.org/A374342) | [A374343](https://oeis.org/A374343) | | [A374345](https://oeis.org/A374345) |
| 0 on the diagonal, first n−1 primes off it (`d0prime`) | [A374386](https://oeis.org/A374386) | [A374387](https://oeis.org/A374387) | [A374388](https://oeis.org/A374388) | [A374389](https://oeis.org/A374389) | | [A374390](https://oeis.org/A374390) |

The published data stop at n = 10 … 14 for the determinants and n = 10 … 11 for the permanents
(A374283 already reaches n = 15). Run 4 on AWS (see [`../aws`](../aws)) aims at determinants to
n = 15 (n = 16 for the four diagonal families) and permanents to n = 13 (n = 14 for the diagonal ones).

## Method

**Determinants, exactly.** Every arrangement is enumerated, and every determinant is computed
exactly: as residues modulo two primes just below 2^62, combined by the Chinese remainder theorem. The
program checks at the start that Hadamard's bound (each row holds r_0 once and every other value at
most twice) is far below half the modulus, so the signed result is the true determinant.

The residues come from the Levinson–Durbin recursion, run along a depth-first search over
r_0, r_1, …: the leading k × k block T_k depends only on r_0 … r_{k−1}, and
det T_{k+1} = det T_k · E_k, so each new entry costs O(k) instead of a new O(n³) elimination. The last
two entries are done together from their parent's state in O(1) each:
with φ = φ_{n−3}, e = E_{n−3} and the leaf (r_{n−2}, r_{n−1}) = (a, b),

    num₁ = a − Σ_{j=1}^{n−3} φ_j r_{n−2−j},   S₁ = Σ_{j=1}^{n−3} φ_j r_{n−1−j},   S₂ = Σ_{j=1}^{n−3} φ_{n−2−j} r_{n−1−j},
    N₂ = e (b − S₁) + num₁ (S₂ − r_1),   G = e² − num₁²,   det T_n = det T_{n−3} · (G² − N₂²) / e,

and the divisions by e are done in batches of 64 with one modular inversion (Montgomery's trick).
Where a leading block is singular modulo p (for example r_0 = 0, so T_1 = [0]) the recursion restarts
further down from a direct solve, and any leaf without a valid recursion is done by Gaussian
elimination modulo p.

**Permanents, exactly.** Glynn's formula with a Gray code (2^{n−1} terms per matrix), summed in exact
192-bit integer arithmetic, so no bound on the result is assumed.

The search is split into tasks by the first free entries; finished tasks go to a log file, so an
interrupted run resumes where it stopped. For each n the program prints the minimum and maximum
determinant, the largest |det|, the smallest nonzero |det|, or the minimum and maximum permanent, each
with the lexicographically first row reaching it, and the number of rows examined (checked against
n! or (n−1)!).

    gcc -O3 -march=native -pthread -o stoep stoep.c -lm
    ./stoep det int1 13 8          # mode, value set, n, threads [, log file]
    python3 check.py 8 11 9        # threads, largest n checked against OEIS (det, perm)

## Checks

`check.py`:

- `./stoep selftest`: the Levinson residues equal Gaussian elimination on 4000 random rows with zero
  and negative entries (so the restart paths are exercised);
- an independent brute force in Python, for all seven value sets: every row, exact determinants
  (Bareiss) for n ≤ 7 and permanents (Ryser) for n ≤ 6; the extremes and their lexicographically first
  rows agree exactly with `stoep`;
- every published term with n ≤ 11 (determinants) and n ≤ 9 (permanents): 352 terms, all agree;
- every row `stoep` reports is recomputed exactly in Python.

The AWS run also recomputes the larger published terms (n = 12 for the first three families, n = 11 …
14 for the others, n = 10 … 11 for the permanents) before going further.
