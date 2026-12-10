# A393110 – Gilbreath's conjecture, independently verified to 2.333 × 10^15

[OEIS A393110](https://oeis.org/A393110): a(n) = G(π(10^n)), the depth of the Gilbreath
triangle built from all primes below 10^n.

Write the primes in a row, then the absolute differences of neighbours underneath, and keep
going. Gilbreath's conjecture (Proth, 1878) says every row after the first starts with 1.
Odlyzko (1993) showed that once every entry of a row other than the first is 0 or 2, the
first entry stays 1 forever. So you only need to follow the rows down to the deepest one that
still contains an entry bigger than 2. That depth is G.

## Result

| | |
|---|---|
| Verified | every prime below **2.333 × 10^15** (67,908,745,536,382 primes) |
| Depth there | G = **969** (deepest row with an entry > 2: row 968, first reached in chunk 16931, i.e. primes between 1.6931 × 10^15 and 1.6932 × 10^15) |
| Agreement with OEIS | π(10^n) and G(π(10^n)) match the published values for n = 11…15 in the run, and for n = 3…10 in the self-test |
| Cross-check | the Mac and AWS runs overlap on 14,690 chunks (everything below 1.469 × 10^15); all 14,690 agree |
| Compute | 629 CPU-hours (M5 Pro MacBook Pro + AWS Graviton4); the AWS part used roughly $7 of free credits |

```
G(pi(1e11)) = 417   primes = 4,118,054,813        pi ok, G matches OEIS
G(pi(1e12)) = 481   primes = 37,607,912,018       pi ok, G matches OEIS
G(pi(1e13)) = 635   primes = 346,065,536,839      pi ok, G matches OEIS
G(pi(1e14)) = 693   primes = 3,204,941,750,802    pi ok, G matches OEIS
G(pi(1e15)) = 800   primes = 29,844,570,422,669   pi ok, G matches OEIS
```

**Context.** This is an independent check, not a record. J. F. Colonna published 1.5 × 10^15
(March 2026), Lilian Delaveau reached 10^16 (a(16) = 969), and Jeff Sponaugle published
a(17) = 1199 on 7 Dec 2026 while this run was going, with a search to 10^18 under way. The run
was stopped at 2.333 × 10^15 once a(17) was published.

## Files

| | |
|---|---|
| `gilbreath.cpp`, `tri_cpu.hpp`, `Makefile` | the verifier (C++17, needs [primesieve](https://github.com/kimwalisch/primesieve)) |
| `gpu_backend.*`, `tri_sg.metal`, `gpu/` | optional Apple-GPU (Metal) backend and the benchmarks used to tune it |
| `cloud/` | scripts used to run it on AWS spot machines as a systemd service |
| `logs/mac.log.gz` | the MacBook run, 0 → 1.469 × 10^15 (14,690 chunks) |
| `logs/aws-london.log.gz` | the AWS run (c8g.48xlarge, 192 Graviton4 cores), seeded with the Mac log and continued to 2.333 × 10^15 |

The logs are gzipped (`gunzip -k logs/*.gz`). Every line of a log is one finished chunk of width 10^11: its prime count, the depth reached,
whether the first column was checked, and the first and last prime. `./gilbreath status --log
FILE` recomputes the summary above from a log; `./gilbreath merge A B --out C` checks that two
logs agree on every chunk they share.

## How it works

- The range is cut into chunks of width 10^11. Each chunk takes its own primes plus 1,280 extra
  primes past its end, so chunks are independent and can run on any number of machines in any
  order (`--shard i/n`).
- Rows that provably contain only 0s and 2s are skipped exactly, without approximation.
- Each finished chunk is appended to the log immediately (with `fsync`), so a run can be stopped
  or killed at any moment and resumed without losing finished work. Spot-instance interruptions
  on AWS were handled this way.
- `./gilbreath selftest` checks the code against brute force and the published values up to
  10^10 before any run.

## Build and run

```
brew install primesieve          # or: apt install libprimesieve-dev
make
./gilbreath selftest             # must end with "All tests passed"
./gilbreath bench --at 1e16      # speed check
./gilbreath run --target 1e16    # Ctrl-C once to stop cleanly; same command resumes
./gilbreath status
```

Speeds measured: ~2.5 × 10^10 numbers/s on an M5 Pro MacBook Pro (about 1.2× more with `make gpu`
and `--gpu`), ~0.74 × 10^9 numbers/s per Graviton4 core (~1.4 × 10^11/s on 192 cores).

## References

- F. Proth, Sur la série des nombres premiers, Nouv. Corresp. Math. 4 (1878), 236–240.
- A. M. Odlyzko, Iterated absolute values of differences of consecutive primes, Math. Comp. 61 (1993), 373–380.
- [OEIS A393110](https://oeis.org/A393110), and the links there to Colonna, Delaveau and Sponaugle.
