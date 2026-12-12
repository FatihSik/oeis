# OEIS computations

Programs, data and write-ups for computing terms of sequences in the
[On-Line Encyclopedia of Integer Sequences](https://oeis.org): extending sequences that need
more terms, independently checking published terms, and preparing b-files for submission.

## Sequences

| Sequence | Topic | Status | Result |
|---|---|---|---|
| [A393110](A393110-gilbreath/) | Gilbreath's conjecture: depth of the difference triangle of the primes below 10^n | Stopped (a(17) published elsewhere first) | Independent verification for every prime below **2.333 × 10^15**; matches the published a(11)…a(15); Mac and AWS runs agree on all 14,690 shared chunks |
| [A402424](A402424-gilbreath-gaps/) | Difference triangle of the first n prime gaps | Done | Extended from 92 to **10^6 terms** (a(10^6) = 146, as stated in the entry); new formula linking it to A000232, checked for all n ≤ 10^6 |
| [A403325, A403326, A403328, A403329](A403325-hessenberg-toeplitz/) | Largest/smallest determinant and permanent of Hessenberg–Toeplitz matrices with entries 1…n+1 | Done | Extended all four from n = 10 to **n = 16** (a(11)–a(15) published, a(16) submitted); every value re-checked independently |
| [A392188 and 9 related](A392188-circulant/) | Largest/smallest determinant and permanent of circulant matrices whose rows are permutations | Code ready, AWS run not started | Aim: determinants to n = 18, permanents to n = 15 (3–4 new terms each); all published terms reproduced |
| [A403256](A403256-distinct-sums-products/) | Permutations with all i + p(i) distinct and all i·p(i) distinct | Code ready, AWS run not started | Aim: n = 17 … 20; all published terms reproduced |
| [A399959](A399959-klein-bottle-dimers/) | Domino tilings of a grid on the Klein bottle | Code ready, AWS run not started | Aim: antidiagonals 7 … 20 (183 new terms, as a b-file); all 27 published terms reproduced |

## Layout

Each sequence has its own folder, named `A<number>-<short-name>`, containing:

- `README.md`: the definition, method, checks against known terms, and results;
- the program (usually C++), with build instructions;
- the output: a b-file (`bNNNNNN.txt`, OEIS format `n a(n)` per line) and any larger data, gzipped;
- logs or scripts for long runs (e.g. on AWS), where there were any.

Long runs on AWS go through one shared queue: see [`aws/`](aws/). The newer programs share
[`common/tasklog.hpp`](common/tasklog.hpp) (resumable task logs); each folder keeps its own copy so
that it builds on its own.

## Choosing a sequence

Good candidates are entries with the keyword `more` (more terms wanted) whose next term is out of
reach of a quick script but within reach of a well-optimised program on a laptop or a rented
many-core machine. Before starting, check the entry's EXTENSIONS and links, and search for anyone
already running the same computation.

## Licence

MIT. Terms computed here may be freely added to the OEIS.

Fatih Sik
