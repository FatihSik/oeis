# A398917: chord diagrams with no symmetry under the dihedral group

[A398917](https://oeis.org/A398917): the number of regular orbits (orbits of the full size 4n) of
chord diagrams on 2n points of a circle under the dihedral group of order 4n, that is, the number of
chord diagrams with n chords up to rotation and reflection that have no rotational or reflective
symmetry. The total number of orbits is [A054499](https://oeis.org/A054499).

The entry had a(1) … a(15). This folder computes **a(1) … a(300)**.

## Method

Möbius inversion on the subgroup lattice of the dihedral group D (order 4n) acting on Z/2n. The
number of diagrams whose stabilizer is trivial is Σ_H μ(1, H) Fix(H), and a(n) is that number
divided by 4n.

- The subgroups are C_d = ⟨r^(2n/d)⟩ and D_d^(i) = ⟨r^(2n/d), r^i s⟩ (i = 0 … 2n/d − 1) for d | 2n,
  with μ(1, C_d) = μ(d) and μ(1, D_d^(i)) = −d·μ(d).
- A chord diagram is a fixed-point-free involution of the 2n points, and it is fixed by H exactly when
  it commutes with H. Such H-equivariant involutions are counted orbit type by orbit type: for m point
  orbits whose stabilizers are conjugate to K, with W = N_H(K)/K, the number is
  Σ_j m!/((m−2j)! j! 2^j) · |W|^j · t^(m−2j), where t is the number of elements of W of order 2;
  Fix(H) is the product over orbit types.

`a398917.py` does this with explicit permutations (no shortcuts), so every step is checked by the
self-test: `python3 a398917.py selftest`, `python3 a398917.py terms N`.

For n = 1 the group of order 4 acts on 2 points with a nontrivial kernel, so a(1) = 0.

## Checks

- μ(1, H) from the formula equals μ computed from the subgroup lattice itself, for n = 2 … 8.
- Fix(H) equals a brute-force count over all chord diagrams for every subgroup H, n = 2 … 6, and the
  regular-orbit count equals a brute-force orbit enumeration for n = 2 … 6 (up to 10395 diagrams).
- All 15 published terms are reproduced.
- Burnside's lemma with the same Fix routine reproduces A054499(2 … 22), the total number of orbits.
- a(1 … 300) were computed twice, on two different machines, with identical output.

## Results

`b398917.txt`: a(n) for n = 1 … 300.

a(16) … a(22): 2998417252355055, 93127343318143792, 3078376276530749297, 107905190894931777216,
3997887332476647113699, 156107981624138911021246, 6407523064446252818441427.

The whole table takes about 15 minutes on one core.
