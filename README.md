# OEIS computations

Programs, data and write-ups for computing terms of sequences in the
[On-Line Encyclopedia of Integer Sequences](https://oeis.org): extending sequences that need
more terms, independently checking published terms, and preparing b-files for submission.

## Sequences

| Sequence | Topic | Status | Result |
|---|---|---|---|
| [A393110](A393110-gilbreath/) | Gilbreath's conjecture: depth of the difference triangle of the primes below 10^n | Stopped (a(17) published elsewhere first) | Independent verification for every prime below **2.333 × 10^15**; matches the published a(11)…a(15); Mac and AWS runs agree on all 14,690 shared chunks |
| [A402424](A402424-gilbreath-gaps/) | Difference triangle of the first n prime gaps | Done | Extended from 92 to **10^6 terms** (a(10^6) = 146, as stated in the entry); new formula linking it to A000232, checked for all n ≤ 10^6 |
| [A403325, A403326, A403328, A403329](A403325-hessenberg-toeplitz/) | Largest/smallest determinant and permanent of Hessenberg–Toeplitz matrices with entries 1…n+1 | Done (one term to submit) | Extended all four from n = 10 to **n = 16**; every value re-checked independently. Published to n = 16, except A403328 (to n = 15): its a(16) waits for another contributor's open draft |
| [A392188 and 9 related](A392188-circulant/) | Largest/smallest determinant and permanent of circulant matrices whose rows are permutations | AWS run 3 in progress (determinants for n = 19) | Determinants to **n = 18** and permanents to **n = 15**, published for A328030 (including a corrected a(15)), A392187, A392188, A392189, A392192 and A392193. A309257, A392190, A392191, A392338 and rows 16–19 of A328029 go in after run 3, with the n = 19 terms |
| [A403256](A403256-distinct-sums-products/) | Permutations with all i + p(i) distinct and all i·p(i) distinct | Done | Extended from n = 16 to **n = 20** (published); all published terms reproduced |
| [A399959](A399959-klein-bottle-dimers/) | Domino tilings of a grid on the Klein bottle | Submitted, in review | b-file for antidiagonals 1 … **20** (n = 2 … 211, 183 new terms); all 27 published terms reproduced |
| [A399400](A399400-twisted-torus-dimers/) | Domino tilings of the k-twisted 2n × 2n torus (triangle) | Done | Rows 0 … **24** (325 terms) as a b-file (published). Pfaffian (Kasteleyn) count, checked by an independent transfer-matrix program and, for k = 0, against A335586 |
| [A398917](A398917-asymmetric-chord-diagrams/) | Chord diagrams with no rotational or reflective symmetry | Done | a(1) … **a(300)** as a b-file (published). Möbius inversion over the subgroups of the dihedral group, checked by brute force for small n |
| [A071104, A071103](A071104-propp-problem-29/) | Propp's Problem 29: perfect matchings of Aztec rectangles with extra edges | A071104 done; A071103 waiting for a draft slot | A071104 to **n = 39** (b-file, published) and A071103 to **n = 72**. All published terms reproduced; every term computed a second time with a different elimination order and different primes |
| [A401400 … A401403](A401400-tetromino-avoiding-polyominoes/) | Polyominoes that avoid a given tetromino (rows of A401398) | A401401 and A401403 submitted; A401400 and A401402 waiting for draft slots | 29 new terms in about 3 hours on a laptop: A401400 to **n = 23**, A401401 to **n = 30**, A401402 to **n = 25**, A401403 to **n = 28**. All 77 published terms reproduced, plus brute-force and symmetry (Burnside) checks |

Status as of 15 December 2026.

## Layout

Each sequence has its own folder, named `A<number>-<short-name>`, containing:

- `README.md`: the definition, method, checks against known terms, and results;
- the program (C++, C or Python), with build instructions;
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
