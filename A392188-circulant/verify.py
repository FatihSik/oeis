"""Independent check of the results written by circ (results.txt).

For every result line, rebuilds the circulant matrices of the reported first rows and recomputes,
with exact Python integers, their determinants (fraction-free Bareiss) and permanents (Ryser), and
checks the values reported for each sequence. It also checks the number of matrices evaluated,
(n-1)!/phi(n). It does not re-check optimality: that is what the exhaustive search is for.

usage: python3 verify.py [results.txt]
"""
import sys
from math import factorial, gcd


def circ(row):
    n = len(row)
    return [[row[(j - i) % n] for j in range(n)] for i in range(n)]


def det(M):
    M = [r[:] for r in M]
    n = len(M)
    sign, prev = 1, 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for r in range(k + 1, n):
                if M[r][k]:
                    M[k], M[r] = M[r], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[n - 1][n - 1]


def perm(M):  # Ryser with Gray code
    n = len(M)
    rowsum = [0] * n
    total = 0
    for g in range(1, 1 << n):
        j = (g & -g).bit_length() - 1
        gray = g ^ (g >> 1)
        sgn = 1 if (gray >> j) & 1 else -1
        for i in range(n):
            rowsum[i] += sgn * M[i][j]
        p = 1
        for x in rowsum:
            p *= x
        total += -p if bin(gray).count("1") % 2 else p
    return -total if n % 2 else total


def phi(n):
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


def fields(line):
    out = {}
    for tok in line.split("|")[0].split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out


def ints(s):
    return [int(x) for x in s.split(",")]


def main(path):
    ok = True
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        kind = line.split()[0]
        if kind not in ("det", "perm"):  # e.g. the a328029 lines that share results.txt
            continue
        f = fields(line)
        n = int(f["n"])
        expect = factorial(n - 1) // phi(n)
        good = int(f["classes"]) == expect
        if kind == "det":
            f0, f1 = n * (n - 1) // 2, n * (n + 1) // 2
            a = ints(f["wmax"])
            d0 = det(circ(a))
            R = d0 // f0
            good &= d0 == R * f0 and abs(R) == abs(int(f["maxR"]))
            good &= det(circ([x + 1 for x in a])) == R * f1
            good &= int(f["A328030"]) == abs(R) * f1 and int(f["A392190"]) == abs(R) * f0
            if n % 2 == 0:  # a shift by one flips the sign
                shifted = a[1:] + a[:1]
                good &= det(circ(shifted)) == -d0
                good &= int(f["A392187"]) == -abs(R) * f1 and int(f["A392191"]) == -abs(R) * f0
            b = ints(f["wmin"])
            rmin = det(circ(b)) // f0
            good &= abs(rmin) == int(f["minposR"]) and rmin != 0
            good &= int(f["A309257"]) == abs(rmin) * f1 and int(f["A392338"]) == abs(rmin) * f0
            if f["singular"] == "1":
                good &= det(circ(ints(f["wsing"]))) == 0
            if n % 2 == 1:
                want = 0 if f["singular"] == "1" else abs(rmin)
                good &= int(f["A392187"]) == want * f1 and int(f["A392191"]) == want * f0
            for row in (a, b):
                good &= sorted(row) == list(range(n))
            print(f"det  n={n}: {'ok' if good else 'MISMATCH'}  (A328030 {f['A328030']}, A309257 {f['A309257']})")
        elif kind == "perm":
            checks = [("A392188", "w188", 1), ("A392189", "w189", 1), ("A392192", "w192", 0), ("A392193", "w193", 0)]
            for seq, key, base in checks:
                row = ints(f[key])
                good &= sorted(row) == list(range(base, base + n))
                good &= perm(circ(row)) == int(f[seq])
            print(f"perm n={n}: {'ok' if good else 'MISMATCH'}  (A392188 {f['A392188']})")
        else:
            continue
        ok &= good
    print("all results check out" if ok else "PROBLEM")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "results.txt"))
