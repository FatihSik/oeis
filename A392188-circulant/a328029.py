#!/usr/bin/env python3
"""First rows for A328029 (lexicographically earliest permutation of 1..n whose circulant matrix has
the maximum determinant A328030(n)), from the 'det' lines of results.txt written by ./circ det N.

./circ lists every class (orbit under k -> u*k + s, u a unit mod n) whose |R| is the maximum (wmaxall,
rows 0..n-1, counted in maxclasses). Every maximising row of 1..n is c(k) + 1 for c in such a class, or
for the complement n-1-c of such a class (complementing negates every f(w^j), j > 0, so it keeps |R|).
This script builds all those rows, keeps the ones whose determinant (computed exactly, Bareiss) equals
A328030(n), and prints the smallest. Rows for n = 9..15 are checked against the A328029 b-file.

  python3 a328029.py [results.txt]
"""
import re
import sys
from math import gcd

KNOWN = {  # rows of the A328029 b-file
    9: [1, 2, 4, 8, 6, 7, 5, 3, 9],
    10: [1, 2, 10, 7, 8, 3, 9, 5, 4, 6],
    11: [1, 2, 6, 11, 7, 9, 4, 8, 5, 3, 10],
    12: [2, 1, 7, 3, 12, 5, 9, 10, 4, 6, 11, 8],
    13: [1, 2, 12, 13, 5, 10, 6, 11, 3, 9, 8, 4, 7],
    14: [1, 2, 12, 5, 14, 10, 4, 11, 9, 8, 7, 6, 13, 3],
    15: [1, 2, 10, 8, 14, 4, 12, 6, 7, 15, 11, 3, 13, 9, 5],
}
KEEP = 64  # circ.cpp lists at most this many classes


def det(row):
    n = len(row)
    m = [[row[(j - i) % n] for j in range(n)] for i in range(n)]
    sign, prev = 1, 1
    for k in range(n - 1):
        if m[k][k] == 0:
            for i in range(k + 1, n):
                if m[i][k]:
                    m[k], m[i] = m[i], m[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * m[k][k] - m[i][k] * m[k][j]) // prev
        prev = m[k][k]
    return sign * m[n - 1][n - 1]


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "results.txt"
    lines = {}
    for line in open(path):
        m = re.match(r"det n=(\d+) .*maxclasses=", line)
        if m:
            lines[int(m.group(1))] = line  # the last line for each n wins
    ok = True
    for n in sorted(lines):
        f = dict(t.split("=", 1) for t in lines[n].split() if "=" in t)
        best, nclass = int(f["A328030"]), int(f["maxclasses"])
        reps = [[int(x) for x in r.split(",")] for r in f["wmaxall"].split(";")]
        if nclass > KEEP or len(reps) != nclass:
            print(f"n={n}: {nclass} maximising classes but only {len(reps)} listed - cannot decide")
            ok = False
            continue
        rows = set()
        for c in reps:
            for base in (c, [n - 1 - x for x in c]):
                for u in range(1, n):
                    if gcd(u, n) == 1:
                        for s in range(n):
                            rows.add(tuple(base[(u * k + s) % n] + 1 for k in range(n)))
        good = sorted(r for r in rows if det(list(r)) == best)
        if not good:
            print(f"n={n}: no row reaches A328030({n}) = {best} - PROBLEM")
            ok = False
            continue
        first = list(good[0])
        note = ""
        if n in KNOWN:
            same = first == KNOWN[n]
            ok = ok and same
            note = "  (matches the A328029 b-file)" if same else f"  MISMATCH with the b-file row {KNOWN[n]}"
        print(f"a328029 n={n} classes={nclass} rows={len(good)} first={','.join(map(str, first))}{note}")
    print("all rows check out" if ok else "PROBLEM")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
