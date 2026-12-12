# A403325, A403326, A403328, A403329 – extremal Hessenberg–Toeplitz matrices

Four sequences by Stefano Spezia (Dec 2026). Take an n × n upper Hessenberg–Toeplitz matrix
whose n + 1 diagonals (one subdiagonal b, the main diagonal a₀ and the superdiagonals
a₁ … aₙ₋₁) hold the integers 1 … n + 1, each once:

| Sequence | a(n) |
|---|---|
| [A403325](https://oeis.org/A403325) | maximum determinant |
| [A403326](https://oeis.org/A403326) | minimum determinant |
| [A403328](https://oeis.org/A403328) | maximum permanent |
| [A403329](https://oeis.org/A403329) | minimum permanent |

The original entries went up to n = 10. This folder extends all four to n = 16; a(11)–a(15) were
published in Dec 2026 and a(16) has been submitted.

## New terms

| n | A403325 (max det) | A403326 (min det) | A403328 (max perm) | A403329 (min perm) |
|---|---|---|---|---|
| 11 | 17506288860299 | −3820692555685 | 267449797011827 | 443520 |
| 12 | 899911891116200 | −164164858341392 | 16830983703181792 | 1514272 |
| 13 | 50179466073198433 | −7890667506535031 | 1150287408562470737 | 5170048 |
| 14 | 3015979298817504796 | −400948150555252304 | 84841822790206269376 | 17651648 |
| 15 | 194402899335279073999 | −21927743770340160049 | 6717138888763967316143 | 60266496 |
| 16 | 13377431219985545367319 | −1284359304147477053976 | 568201157327195428208768 | 205762688 |

Matrices attaining them, written as b, a₀, a₁, …, aₙ₋₁:

| n | max det | min det |
|---|---|---|
| 11 | 12,11,1,10,2,9,3,8,4,7,5,6 | 12,11,1,7,8,2,10,3,9,4,6,5 |
| 12 | 13,12,1,11,2,10,3,9,4,8,5,7,6 | 13,12,1,9,8,2,11,3,10,4,7,5,6 |
| 13 | 14,13,1,12,2,11,3,10,4,9,5,8,6,7 | 14,13,1,10,8,3,12,2,11,4,9,5,7,6 |
| 14 | 15,14,1,13,2,12,3,11,4,10,5,9,6,8,7 | 15,14,1,11,8,4,13,2,12,3,10,5,9,6,7 |
| 15 | 16,15,1,14,2,13,3,12,4,11,5,10,6,9,7,8 | 16,15,1,13,9,4,14,2,12,3,11,5,10,6,8,7 |
| 16 | 17,16,1,15,2,14,3,13,4,12,5,11,6,10,7,9,8 | 17,16,1,15,10,4,13,2,14,3,12,5,11,6,9,7,8 |

The maximum permanent is always attained at b = n + 1, a = n, n − 1, …, 1 and the minimum
permanent at b = 1, a = 2, 3, …, n + 1 (for n = 11 … 16).

## Observations (checked, not proved)

- **A403328(n) = [A403267](https://oeis.org/A403267)(n) for 7 ≤ n ≤ 16**: the maximum permanent is the
  permanent of the matrix in A403267. (For n ≤ 6 they differ: A403328(2) = 11, A403267(2) = 7.)
  A proof for all n ≥ 7 has since been proposed for the entry by others (pending review on OEIS).
- **A403329(n) = 4·a(n−1) − 2·a(n−2)** holds for all terms from n = 4 to 16; a(16) was predicted
  by it before the search finished.
- For n = 11 … 16 the maximum determinant is attained at b = n + 1 and
  a = n, 1, n − 1, 2, n − 2, 3, … (alternating from the top and the bottom); this is not the
  case for n = 10.

## Method

Expanding along the first column gives, with D₀ = P₀ = 1,

```
D_k = Σ_{i=1..k} (−b)^(i−1) · a_(i−1) · D_(k−i)     determinant of the leading k × k block
P_k = Σ_{i=1..k}    b ^(i−1) · a_(i−1) · P_(k−i)     permanent
```

D_k depends only on b, a₀ … a_(k−1), so a depth-first search over b, a₀, a₁, … shares all
prefix work. The last three positions are filled in closed form, so the deepest levels cost O(1)
per matrix. Every one of the (n + 1)! matrices is evaluated exactly in 128-bit integers.

The search is split into (n+1)·n·(n−1)·(n−2) tasks (one per choice of b, a₀, a₁, a₂); each
finished task is appended to a log at once, so the run survives interruptions (it ran on an AWS
spot c8g.48xlarge, 192 Graviton4 cores). Running times there: n = 13 about 1 minute, n = 14 about
18 minutes (before the closed-form speed-up, which made it 3.5× faster), n = 15 about 70 minutes and
n = 16 about 25 hours (after it). The n = 16 run was stopped once by a spot-price rise and resumed
on an m8g.48xlarge (same Graviton4 cores) from its log, losing no finished work.

## Checks

- `./ht selftest` reproduces all four published sequences for n = 2 … 10 before any run.
- The optimised and the original version of the program gave identical results on every one of
  the 11,880 tasks for n = 11.
- `verify.py` rebuilds every reported matrix explicitly and recomputes its determinant
  (Bareiss elimination) and permanent (Ryser's formula) independently: all values agree.

## Files

| | |
|---|---|
| `ht.cpp` | the search (`./ht selftest`, `./ht run N`, `./ht status N`) |
| `verify.py` | independent check of the reported values and matrices |
| `results-aws.txt` | the result lines written by the AWS runs (n = 13 … 16; n = 13 … 15 appear more than once because the queue re-ran them from their finished logs after each restart) |
| `setup.sh`, `run_all.sh`, `ht.service` | how it was run on the cloud machine (n = 13 … 16 in turn, resumable, shuts the machine down when done) |

```
g++ -O3 -std=c++17 -march=native -pthread -o ht ht.cpp    # -mcpu=native on ARM
./ht selftest
./ht run 12
```
