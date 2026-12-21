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

## Results (Dec 2026)

Run 4 on AWS (Dec 18–19 2026, 192 Graviton4 cores; [`results-aws-run4.txt`](results-aws-run4.txt)) plus one
laptop run for d1prime n = 10 ([`results-laptop.txt`](results-laptop.txt)). Every first row reported was
recomputed exactly (184 rows: Bareiss for determinants, Ryser for permanents), every row count equals
n! or (n−1)!, and all 31 published terms that the run recomputed agree. A374343(10) = 27 was also checked by
an independent Python brute force over all 9! rows. Determinants for the four diagonal families and
permanents to n = 14 for d1int and d1prime finished; the run stopped (spot price above the cap) during
d0prime permanents n = 14, so A374390(14) is not here.

128 new terms:

| Sequence | | Values | Quantity | Published to n | New terms |
|---|---|---|---|---|---|
| [A350953](https://oeis.org/A350953) | det | `int1` | mindet | 12 | a(13) = -13462146617247588, a(14) = -1240006629949011873, a(15) = -85424514128810640105 |
| [A350954](https://oeis.org/A350954) | det | `int1` | maxdet | 12 | a(13) = 16167192043970643, a(14) = 1179142121841523773, a(15) = 96075737617373573345 |
| [A356865](https://oeis.org/A356865) | det | `int1` | minabsnz | 12 | a(13) = 4, a(14) = 4, a(15) = 1 |
| [A350955](https://oeis.org/A350955) | det | `prime` | mindet | 12 | a(13) = -81657600426287786379069, a(14) = -26318719101273295047343300, a(15) = -7110089389699683366857136768 |
| [A350956](https://oeis.org/A350956) | det | `prime` | maxdet | 12 | a(13) = 88703866949077449784840, a(14) = 28359066020063518323846592, a(15) = 6744145737245518919831597712 |
| [A348891](https://oeis.org/A348891) | det | `prime` | minabsnz | 12 | a(13) = 656883, a(14) = 436995, a(15) = 314496 |
| [A358323](https://oeis.org/A358323) | det | `int0` | mindet | 12 | a(13) = -11709061812607241, a(14) = -1079668668420545931, a(15) = -75524737169251206816 |
| [A358324](https://oeis.org/A358324) | det | `int0` | maxdet | 12 | a(13) = 13908500553049466, a(14) = 1017888599251303027, a(15) = 84729664941434537882 |
| [A358325](https://oeis.org/A358325) | det | `int0` | minabsnz | 12 | a(13) = 3, a(14) = 3, a(15) = 1 |
| [A374239](https://oeis.org/A374239) | det | `d1int` | mindet | 14 | a(15) = -34662541126632310000, a(16) = -3128265047570258054025 |
| [A374240](https://oeis.org/A374240) | det | `d1int` | maxdet | 14 | a(15) = 45801640438836307035, a(16) = 3702417131895463610343 |
| [A374241](https://oeis.org/A374241) | det | `d1int` | maxabs | 14 | a(15) = 45801640438836307035, a(16) = 3702417131895463610343 |
| [A374242](https://oeis.org/A374242) | det | `d1int` | minabsnz | 14 | a(15) = 1, a(16) = 1 |
| [A374279](https://oeis.org/A374279) | det | `d0int` | mindet | 11 | a(12) = -107736873491131, a(13) = -5584753422587872, a(14) = -876805502208902529, a(15) = -39968774158318967804, a(16) = -4728301325127963603011 |
| [A374280](https://oeis.org/A374280) | det | `d0int` | maxdet | 10 | a(11) = 2418538080316, a(12) = 109347863258000, a(13) = 9290930605063240, a(14) = 545609153529475692, a(15) = 65219432127133536000, a(16) = 4482887909864108268405 |
| [A374281](https://oeis.org/A374281) | det | `d0int` | maxabs | 10 | a(11) = 2418538080316, a(12) = 109347863258000, a(13) = 9290930605063240, a(14) = 876805502208902529, a(15) = 65219432127133536000, a(16) = 4728301325127963603011 |
| [A374282](https://oeis.org/A374282) | det | `d0int` | minabsnz | 10 | a(11) = 4, a(12) = 1, a(13) = 6, a(14) = 4, a(15) = 6, a(16) = 1 |
| [A374340](https://oeis.org/A374340) | det | `d1prime` | mindet | 10 | a(11) = -147736557183228288, a(12) = -30470477473988536000, a(13) = -13531016616092161356347, a(14) = -6378789246302997896747840, a(15) = -2212888560753778667844930560, a(16) = -906758704718519779699984258020 |
| [A374341](https://oeis.org/A374341) | det | `d1prime` | maxdet | 10 | a(11) = 177295971078359575, a(12) = 27521512330904808384, a(13) = 12686302198773519124640, a(14) = 11204680881617197280058000, a(15) = 1849050220573233799572541532, a(16) = 910456733920624643576905888576 |
| [A374342](https://oeis.org/A374342) | det | `d1prime` | maxabs | 10 | a(11) = 177295971078359575, a(12) = 30470477473988536000, a(13) = 13531016616092161356347, a(14) = 11204680881617197280058000, a(15) = 2212888560753778667844930560, a(16) = 910456733920624643576905888576 |
| [A374343](https://oeis.org/A374343) | det | `d1prime` | minabsnz | 9 | a(10) = 27, a(11) = 3744, a(12) = 289541, a(13) = 170680, a(14) = 172211, a(15) = 17784000, a(16) = 14646384 |
| [A374386](https://oeis.org/A374386) | det | `d0prime` | mindet | 11 | a(12) = -35703304565698048000, a(13) = -13244985312809934155220, a(14) = -7014215208705891086375156, a(15) = -2338491595581041215226876712, a(16) = -919411541343104880034730315712 |
| [A374387](https://oeis.org/A374387) | det | `d0prime` | maxdet | 11 | a(12) = 31781902855740168000, a(13) = 13502231930975469107360, a(14) = 11510197748689223895626572, a(15) = 2085609761953565862066284288, a(16) = 976643877993394299952517916480 |
| [A374388](https://oeis.org/A374388) | det | `d0prime` | maxabs | 11 | a(12) = 35703304565698048000, a(13) = 13502231930975469107360, a(14) = 11510197748689223895626572, a(15) = 2338491595581041215226876712, a(16) = 976643877993394299952517916480 |
| [A374389](https://oeis.org/A374389) | det | `d0prime` | minabsnz | 11 | a(12) = 475200, a(13) = 2238288, a(14) = 2276820, a(15) = 2726784, a(16) = 9978084 |
| [A351019](https://oeis.org/A351019) | perm | `int1` | minperm | 11 | a(12) = 42745359296982840, a(13) = 6053953560241406024 |
| [A351020](https://oeis.org/A351020) | perm | `int1` | maxperm | 11 | a(12) = 41696644826730884722, a(13) = 12127128545253330834169 |
| [A351021](https://oeis.org/A351021) | perm | `prime` | minperm | 10 | a(11) = 1504015479929920222, a(12) = 535330836321161794337, a(13) = 234226114895846307565989 |
| [A351022](https://oeis.org/A351022) | perm | `prime` | maxperm | 10 | a(11) = 4918088895006839205248, a(12) = 5348869590591510065629952, a(13) = 6627606095414799610085331456 |
| [A358326](https://oeis.org/A358326) | perm | `int0` | minperm | 11 | a(12) = 1923714619291618, a(13) = 263867912719779836 |
| [A358327](https://oeis.org/A358327) | perm | `int0` | maxperm | 11 | a(12) = 8576474429033592168, a(13) = 2500716746799717560884 |
| [A374278](https://oeis.org/A374278) | perm | `d1int` | maxperm | 10 | a(11) = 29724574313916544, a(12) = 7255531580612853381, a(13) = 2089338968671927560960, a(14) = 700792371353239852289810 |
| [A374345](https://oeis.org/A374345) | perm | `d1prime` | maxperm | 10 | a(11) = 575418259974772765440, a(12) = 508558710260643722997760, a(13) = 674185075758071002595335936, a(14) = 1003883731976419593273398221824 |
| [A374390](https://oeis.org/A374390) | perm | `d0prime` | maxperm | 10 | a(11) = 541488205668656242876, a(12) = 481864623633228113575568, a(13) = 643002976777607423528088708 |
