# Counting up to symmetry with Burnside's lemma

New terms for 34 OEIS sequences that count objects up to rotations, reflections or renaming (Dec 2026).

If a group G acts on a finite set of objects, the number of classes is the average over g in G of the number of
objects fixed by g. The number of all objects is often known much further than the number of classes, and the
objects fixed by a symmetry other than the identity are few, so counting only those extends the sequence.

| Sequence | Last n in OEIS (Dec 30 2026) | Last n here |
|---|---|---|
| [A359022](https://oeis.org/A359022): Number of inequivalent tilings of a 6 X n rectangle using integer-sided square tiles. | 18 | 500 |
| [A359024](https://oeis.org/A359024): Number of inequivalent tilings of an 8 X n rectangle using integer-sided square tiles. | 20 | 500 |
| [A359025](https://oeis.org/A359025): Number of inequivalent tilings of a 9 X n rectangle using integer-sided square tiles. | 8 | 400 |
| [A359026](https://oeis.org/A359026): Number of inequivalent tilings of a 10 X n rectangle using integer-sided square tiles. | 7 | 400 |
| [A116696](https://oeis.org/A116696): Take an n X n square grid of points in the plane; a(n) = number of non-isomorphic ways to divide the points into two sets using a straight line. | 34 | 1000 |
| [A321614](https://oeis.org/A321614): Number of nonequivalent ways to place 2n nonattacking kings on a 4 X 2n chessboard under all symmetry operations of the rectangle. | 21 | 200 |
| [A279452](https://oeis.org/A279452): Number of nonequivalent ways to place n points on an n X n square grid so that no more than 2 points are on a vertical or horizontal straight line. | 10 | 40 |
| [A279454](https://oeis.org/A279454): Number of nonequivalent ways to place k>=0 points on an n X n square grid so that no more than 2 points are on a vertical or horizontal straight line. | 9 | 40 |
| [A318566](https://oeis.org/A318566): Number of non-isomorphic multiset partitions of multiset partitions of multisets of size n. | 24 | 50 |
| [A323788](https://oeis.org/A323788): Number of non-isomorphic weight-n sets of multisets of multisets. | 7 | 50 |
| [A323789](https://oeis.org/A323789): Number of non-isomorphic weight-n sets of sets of multisets. | 7 | 50 |
| [A323790](https://oeis.org/A323790): Number of non-isomorphic weight-n sets of sets of sets. | 7 | 50 |
| [A323791](https://oeis.org/A323791): Number of non-isomorphic weight-n sets of multisets of sets. | 7 | 50 |
| [A323792](https://oeis.org/A323792): Number of non-isomorphic weight-n multisets of sets of sets. | 7 | 50 |
| [A323793](https://oeis.org/A323793): Number of non-isomorphic weight-n multisets of multisets of sets. | 7 | 50 |
| [A323794](https://oeis.org/A323794): Number of non-isomorphic weight-n multisets of sets of multisets. | 7 | 50 |
| [A197550](https://oeis.org/A197550): Number of free poly-IH8-tiles (holes allowed) with n cells. | 17 | 36 |
| [A197551](https://oeis.org/A197551): Number of free poly-IH18-tiles (holes allowed) with n cells. | 14 | 36 |
| [A197552](https://oeis.org/A197552): Number of free poly-IH19-tiles (holes allowed) with n cells. | 14 | 36 |
| [A197553](https://oeis.org/A197553): Number of free poly-IH12-tiles (holes allowed) with n cells. | 14 | 36 |
| [A197554](https://oeis.org/A197554): Number of free poly-IH14-tiles (holes allowed) with n cells. | 14 | 36 |
| [A350030](https://oeis.org/A350030): a(n) is the number of free n-celled unholey treelike polyominoes. | 18 | 39 |
| [A359522](https://oeis.org/A359522): Number of free, holey, treelike polyominoes of n cells. | 18 | 39 |
| [A243720](https://oeis.org/A243720): Number of inequivalent (mod D_8) ways to place 5 nonattacking knights on an n X n board. | 17 | 60 |
| [A278686](https://oeis.org/A278686): Number of non-equivalent ways to place 7 non-attacking ferses on an n X n board. | 17 | 50 |
| [A279116](https://oeis.org/A279116): Number of non-equivalent ways to place 7 non-attacking kings on an n X n board. | 15 | 50 |
| [A235454](https://oeis.org/A235454): Number of non-equivalent (mod D_4) ways to arrange 3 points on an n X n square grid so that they are not collinear. | 14 | 100 |
| [A235455](https://oeis.org/A235455): Number of non-equivalent (mod D_4) ways to arrange 4 points on an n X n square grid so that no three points are collinear. | 14 | 50 |
| [A235456](https://oeis.org/A235456): Number of non-equivalent (mod D_4) ways to arrange 5 points on an n X n square grid so that no three points are collinear. | 14 | 24 |
| [A235457](https://oeis.org/A235457): Number of non-equivalent (mod D_4) ways to arrange 6 points on an n X n square grid so that no three points are collinear. | 14 | 20 |
| [A234351](https://oeis.org/A234351): Number of non-equivalent (mod D_3) ways to arrange 3 indistinguishable points on a triangular grid of side n so that no three points are collinear. | 17 | 100 |
| [A234352](https://oeis.org/A234352): Number of non-equivalent (mod D_3) ways to arrange 4 indistinguishable points on a triangular grid of side n so that no three points are collinear. | 17 | 60 |
| [A234353](https://oeis.org/A234353): Number of non-equivalent (mod D_3) ways to arrange 5 indistinguishable points on a triangular grid of side n so that no three points are collinear. | 17 | 42 |
| [A234354](https://oeis.org/A234354): Number of non-equivalent (mod D_3) ways to arrange 6 indistinguishable points on a triangular grid of side n so that no three points are collinear. | 17 | 27 |

The terms are in [`b-files`](b-files) (`n a(n)` per line).

## Programs, and what is taken from other entries

| Group | Programs | Taken from other entries |
|---|---|---|
| Tilings of a strip by squares (A359022 ... A359026) | `sqtile.cpp`, `sqtile.py` | Nothing: all tilings and the symmetric ones are counted here. The one term with n equal to the width needs the symmetries of the square and is A224239. |
| Grid divided by a line (A116696) | `light.py` | The formulas in A116696 (D. Applegate) and A114043 (C. W. Wu), and A099957. |
| Kings on a 4 X 2n board (A321614) | `light.py` | Nothing. |
| At most 2 points per row and column (A279452 ... A279454) | `light.py` | Nothing. |
| Nested multisets and sets, 3 levels (A318566 ... A323794) | `nested.cpp`, `nested.py` | Nothing. |
| Polyhexes up to part of the symmetries of the hexagon (A197550 ... A197554) | `hexrot.cpp`, `hexsym.py` | A001207 (fixed), A006535 (one-sided), A347257 and A347258 (with a mirror axis). Only the rotations by 120 and 60 degrees are counted here. |
| Tree-shaped polyominoes without and with holes (A350030 ... A359522) | `symtree_sap.c`, `trees.py` | A006725 (fixed, I. Jensen); A359522 = A131482 - A350030, and A131482 uses A066158. |
| Non-attacking pieces (A243720 ... A279116) | `placesym.cpp`, `placesym.py` | Formulas for all placements: A172136 and A201248 (V. Kotesovec), A194788 (A. Woods). |
| No three points collinear, square grid (A235454 ... A235457) | `placesym.cpp`, `placesym.py` | All arrangements: A045996 (formula), A175383, A194190, A194191. |
| No three points collinear, triangular grid (A234351 ... A234354) | `placesym.cpp`, `placesym.py` | All arrangements: A194132, A194133, A194134 (for 3 points they are counted here). |

`terms.json`, `terms_hex.json` and `ext.py` hold the OEIS terms used as input and for the checks.

    make
    python3 sqtile.py && python3 crosscheck.py
    python3 light.py
    python3 nested.py 50 4 6      # N, processes, number of 60-bit primes
    python3 hexsym.py 36
    python3 placesym.py
    ./symtree_sap 39 && python3 trees.py

Each part takes at most about two minutes on 4 cores of an M5 Pro MacBook Pro.

## Checks

- Every program reproduces all the terms that were in OEIS, and the sums in Burnside's lemma are divisible by the
  order of the group for every n.
- Square tilings: the numbers of all tilings agree with A219925-A219929, and T(k,n) = T(n,k) where two of the
  computed columns meet (`crosscheck.py`).
- A321614: the recurrence conjectured there by Colin Barker holds up to n = 200.
- Nested sets: the definitions were checked by brute force up to weight 4; the results do not change when one prime
  is left out.
- Polyhexes: the mirror-symmetric counts agree with A030225 for n <= 35.
