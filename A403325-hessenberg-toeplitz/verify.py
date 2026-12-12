"""Independent check of the witnesses found by ht.cpp.

Builds each reported n x n Hessenberg-Toeplitz matrix explicitly and recomputes its
determinant (fraction-free Bareiss elimination) and permanent (Ryser's formula) with
exact integers, then compares with the reported values. This checks the values and that
each witness really is a permutation of 1..n+1; it does not re-check optimality, which
is what the exhaustive search in ht.cpp is for.
"""
from itertools import combinations

def matrix(w):
    b, a = w[0], w[1:]
    n = len(a)
    return [[a[j - i] if j >= i else (b if i == j + 1 else 0) for j in range(n)] for i in range(n)]

def det(M):
    M = [r[:] for r in M]; n = len(M); sign = 1; prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for r in range(k + 1, n):
                if M[r][k]:
                    M[k], M[r] = M[r], M[k]; sign = -sign; break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]

def perm(M):  # Ryser, with Gray-code order
    n = len(M); total = 0
    rowsum = [0] * n; s = 0
    for g in range(1, 1 << n):
        j = (g & -g).bit_length() - 1
        gray = g ^ (g >> 1)
        add = 1 if (gray >> j) & 1 else -1
        for i in range(n):
            rowsum[i] += add * M[i][j]
        p = 1
        for i in range(n):
            p *= rowsum[i]
        total += (-1) ** bin(gray).count("1") * p
    return (-1) ** n * total

RESULTS = {  # n: [(value, witness b,a0..a(n-1)) for maxdet, mindet, maxperm, minperm]
    11: [(17506288860299, [12,11,1,10,2,9,3,8,4,7,5,6]),
         (-3820692555685, [12,11,1,7,8,2,10,3,9,4,6,5]),
         (267449797011827, [12,11,10,9,8,7,6,5,4,3,2,1]),
         (443520, [1,2,3,4,5,6,7,8,9,10,11,12])],
    12: [(899911891116200, [13,12,1,11,2,10,3,9,4,8,5,7,6]),
         (-164164858341392, [13,12,1,9,8,2,11,3,10,4,7,5,6]),
         (16830983703181792, [13,12,11,10,9,8,7,6,5,4,3,2,1]),
         (1514272, [1,2,3,4,5,6,7,8,9,10,11,12,13])],
    13: [(50179466073198433, [14,13,1,12,2,11,3,10,4,9,5,8,6,7]),
         (-7890667506535031, [14,13,1,10,8,3,12,2,11,4,9,5,7,6]),
         (1150287408562470737, [14,13,12,11,10,9,8,7,6,5,4,3,2,1]),
         (5170048, [1,2,3,4,5,6,7,8,9,10,11,12,13,14])],
    14: [(3015979298817504796, [15,14,1,13,2,12,3,11,4,10,5,9,6,8,7]),
         (-400948150555252304, [15,14,1,11,8,4,13,2,12,3,10,5,9,6,7]),
         (84841822790206269376, [15,14,13,12,11,10,9,8,7,6,5,4,3,2,1]),
         (17651648, [1,2,3,4,5,6,7,8,9,10,11,12,13,14,15])],
    15: [(194402899335279073999, [16,15,1,14,2,13,3,12,4,11,5,10,6,9,7,8]),
         (-21927743770340160049, [16,15,1,13,9,4,14,2,12,3,11,5,10,6,8,7]),
         (6717138888763967316143, [16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1]),
         (60266496, [1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16])],
    16: [(13377431219985545367319, [17,16,1,15,2,14,3,13,4,12,5,11,6,10,7,9,8]),
         (-1284359304147477053976, [17,16,1,15,10,4,13,2,14,3,12,5,11,6,9,7,8]),
         (568201157327195428208768, [17,16,15,14,13,12,11,10,9,8,7,6,5,4,3,2,1]),
         (205762688, [1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17])],
}

ok = True
for n, rows in RESULTS.items():
    for (val, w), f in zip(rows, [det, det, perm, perm]):
        good = sorted(w) == list(range(1, n + 2)) and f(matrix(w)) == val
        ok &= good
        print(f"n={n:2d} {f.__name__:4s} {val:>22d}  {'ok' if good else 'MISMATCH'}")
print("all witnesses check out" if ok else "PROBLEM")
