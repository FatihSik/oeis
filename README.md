# OEIS computations

Programs and results for sequences in the [On-Line Encyclopedia of Integer Sequences](https://oeis.org),
all around Gilbreath's conjecture on the primes.

| Sequence | What | Result |
|---|---|---|
| [A393110](A393110-gilbreath/) | a(n) = depth of the Gilbreath triangle of all primes below 10^n | Independent verification of Gilbreath's conjecture for every prime below **2.333 × 10^15** (67.9 trillion primes), on a MacBook and AWS Graviton4 spot machines. Matches the published a(11)…a(15); the Mac and cloud runs agree on all 14,690 shared chunks. |
| [A402424](A402424-gilbreath-gaps/) | Gilbreath-style triangle of the first n prime gaps: first row from which no entry exceeds 2 | Extended from 92 terms to **10^6 terms**, with a(10^6) = 146 matching the value stated in the entry. |

Each folder has its own README with the method, how to build and run, and the raw outputs.

Fatih Sik, King's College London
