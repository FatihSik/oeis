#!/usr/bin/env python3
"""Self-test for polytree: (1) with no restriction the counts match A001168 (fixed) and A000105
(free) for n <= 14; (2) the tree-shaped counts match every published term of A131482 up to n = LIM;
(3) for n <= 9 an independent Python enumeration of all fixed polyominoes, with the tree test done
directly (a polyomino with n cells is a tree iff exactly n - 1 pairs of its cells share an edge),
gives the same fixed counts.
  python3 check.py [threads] [LIM]"""
import subprocess, sys
T = sys.argv[1] if len(sys.argv) > 1 else '4'
LIM = int(sys.argv[2]) if len(sys.argv) > 2 else 18
A131482 = [1,1,2,4,11,27,83,255,847,2829,9734,33724,118245,416816,1478602,5267171,18840144,67611472,
           243378415,878407170,3178068821,11523323634,41865833602,152382134767]
def run(p, n):
    out = subprocess.run(['./polytree', p, str(n), T], capture_output=True, text=True, check=True).stdout
    rows = [l.split() for l in out.splitlines() if l and l[0].isdigit()]
    return [int(r[1]) for r in rows], [int(r[2]) for r in rows], 'WARNING' in out
ok = True
fx, fr, w = run('none', 14)
good = fx == [1,2,6,19,63,216,760,2725,9910,36446,135268,505861,1903890,7204874] and \
       fr == [1,1,2,5,12,35,108,369,1285,4655,17073,63600,238591,901971] and not w
print(f"  [{' ok ' if good else 'FAIL'}] no restriction: fixed and free counts n = 1..14 match A001168 and A000105"); ok &= good
fx, fr, w = run('tree', LIM)
good = fr == A131482[:LIM] and not w
print(f"  [{' ok ' if good else 'FAIL'}] tree-shaped: free counts n = 1..{LIM} match A131482 (Burnside sums divisible by 8)"); ok &= good
def norm(c):
    mx = min(x for x, y in c); my = min(y for x, y in c)
    return frozenset((x - mx, y - my) for x, y in c)
level = {frozenset([(0, 0)])}; counts = [1]
for n in range(2, 10):
    nxt = set()
    for P in level:
        for x, y in P:
            for dx, dy in ((1,0),(-1,0),(0,1),(0,-1)):
                c = (x + dx, y + dy)
                if c not in P: nxt.add(norm(P | {c}))
    level = nxt
    counts.append(sum(1 for P in level if sum((x + 1, y) in P for x, y in P) + sum((x, y + 1) in P for x, y in P) == n - 1))
fx9, _, _ = run('tree', 9)
good = fx9 == counts
print(f"  [{' ok ' if good else 'FAIL'}] tree-shaped: fixed counts n = 1..9 equal a brute-force enumeration with a direct tree test"); ok &= good
print("All tests passed." if ok else "SELFTEST FAILED")
sys.exit(0 if ok else 1)
