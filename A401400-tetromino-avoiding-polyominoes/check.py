#!/usr/bin/env python3
"""Self-test for polyavoid: plain polyominoes against A001168 (fixed) and A000105 (free), the four
sequences against every published term, and a brute-force cross-check of the pattern test for small n.
  python3 check.py [threads]"""
import subprocess, sys, itertools
T = sys.argv[1] if len(sys.argv) > 1 else '4'
PUB = {
 'none': ([1,2,6,19,63,216,760,2725,9910,36446,135268,505861,1903890,7204874],
          [1,1,2,5,12,35,108,369,1285,4655,17073,63600,238591,901971]),
 'O': (None, [1,1,2,4,11,27,83,256,849,2844,9790,33999,119394,421856,1499644,5354811,19198118,69062618]),
 'T': (None, [1,1,2,4,7,13,31,66,154,348,824,1909,4512,10553,24935,58507,138002,323989,763172,1791005,4213061]),
 'S': (None, [1,1,2,4,8,15,41,100,279,757,2167,6183,18011,52586,155018,458428,1362828,4063472]),
 'I': (None, [1,1,2,4,9,18,42,93,223,529,1331,3328,8487,21626,55650,143449,371786,965842,2518022,6579484]),
}
def run(p, n):
    out = subprocess.run(['./polyavoid', p, str(n), T], capture_output=True, text=True, check=True).stdout
    rows = [l.split() for l in out.splitlines() if l and l[0].isdigit()]
    warn = 'WARNING' in out
    return [int(r[1]) for r in rows], [int(r[2]) for r in rows], warn, out.splitlines()[0]
ok = True
for p, (fx, fr) in PUB.items():
    n = len(fr)
    fixed, free, warn, head = run(p, n)
    good = free == fr and (fx is None or fixed == fx) and not warn
    ok &= good
    print(f"  [{' ok ' if good else 'FAIL'}] {p}: n = 1..{n} free counts match the published terms" + (" and fixed counts match A001168" if fx else "") + f"   ({head[2:]})")
    if not good:
        print("     got", free)
# brute force: generate all fixed polyominoes up to n=9 by naive closure and test containment directly
SH = {'O': [(0,0),(1,0),(0,1),(1,1)], 'T': [(0,0),(1,0),(2,0),(1,1)], 'S': [(0,0),(1,0),(1,1),(2,1)], 'I': [(0,0),(1,0),(2,0),(3,0)]}
def norm(cells):
    mx = min(x for x, y in cells); my = min(y for x, y in cells)
    return frozenset((x-mx, y-my) for x, y in cells)
def images(cells):
    out = []
    for f in (lambda x,y:(x,y), lambda x,y:(-y,x), lambda x,y:(-x,-y), lambda x,y:(y,-x),
              lambda x,y:(-x,y), lambda x,y:(x,-y), lambda x,y:(y,x), lambda x,y:(-y,-x)):
        out.append(norm([f(x,y) for x,y in cells]))
    return out
level = {frozenset([(0,0)])}; fixed_all = [level]
for n in range(2, 10):
    nxt = set()
    for P in level:
        for x, y in P:
            for dx, dy in ((1,0),(-1,0),(0,1),(0,-1)):
                c = (x+dx, y+dy)
                if c not in P: nxt.add(norm(P | {c}))
    level = nxt; fixed_all.append(level)
for p, sh in SH.items():
    pats = set(images(sh))
    def contains(P):
        for q in pats:
            q0 = next(iter(q))
            for (x, y) in P:            # translate so that the pattern cell q0 lands on (x, y)
                if all((x+a-q0[0], y+b-q0[1]) in P for a, b in q): return True
        return False
    fx_bf = [sum(1 for P in L if not contains(P)) for L in fixed_all]
    fixed, free, warn, head = run(p, 9)
    good = fixed == fx_bf
    ok &= good
    print(f"  [{' ok ' if good else 'FAIL'}] {p}: fixed counts n = 1..9 equal a brute-force enumeration with a direct containment test")
print("All tests passed." if ok else "SELFTEST FAILED")
sys.exit(0 if ok else 1)
