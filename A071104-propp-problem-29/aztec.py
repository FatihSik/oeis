#!/usr/bin/env python3
"""Perfect matchings of the two "Aztec rectangle with extra edges" graphs of Propp's Problem 29
(Enumeration of matchings: problems and progress, 1999), computed exactly by Kasteleyn's method.

  A071104  holey 2n-1 X 2n Aztec rectangle (Figure 13): vertices (x,y) != (0,0) with |x| <= k, |y| <= k,
           |x+y| <= k, |x-y| <= k+1, k = 2n+1; unit horizontal/vertical edges, and diagonal edges
           (|dx| = |dy| = 1) from vertices with x+y odd.
  A071103  n X n+2 Aztec rectangle (Figure 12): 0 <= x,y <= 2n+1, n+1 <= x+y <= 3n+1, |y-x| <= n+2;
           diagonal edges from vertices with x+y+n odd.
(Graph definitions as in Andrew Howroyd's comments on the two entries.)

Method: the graphs are planar (each unit square gets at most one diagonal). Faces are found from the
straight-line embedding; a Kasteleyn orientation (every bounded face has an odd number of clockwise
edges) is built from a spanning tree, peeling faces one at a time; then |Pf| of the signed skew
adjacency matrix is the number of perfect matchings. The Pfaffian is computed modulo primes below 2^30
by a banded skew elimination in C (pfb.c) and recombined by the Chinese remainder theorem, using
enough primes to exceed Hadamard's bound |Pf| <= prod deg(v)^(1/4).

  python3 aztec.py selftest
  python3 aztec.py terms A071104 N1 N2
"""
import sys, math, subprocess, os
from itertools import combinations


def graph(seq, n):
    if seq == 'A071104':
        k = 2 * n + 1
        V = [(x, y) for y in range(-k, k + 1) for x in range(-k, k + 1)
             if (x, y) != (0, 0) and abs(x + y) <= k and abs(x - y) <= k + 1]
        diag_ok = lambda x, y: (x + y) % 2 == 1
    elif seq == 'A071103':
        V = [(x, y) for y in range(0, 2 * n + 2) for x in range(0, 2 * n + 2)
             if n + 1 <= x + y <= 3 * n + 1 and abs(y - x) <= n + 2]
        diag_ok = lambda x, y: (x + y + n) % 2 == 1
    else:
        raise ValueError(seq)
    idx = {v: i for i, v in enumerate(V)}
    E = set()
    for (x, y), i in idx.items():
        for dx, dy in ((1, 0), (0, 1)):
            j = idx.get((x + dx, y + dy))
            if j is not None:
                E.add((i, j))
        if diag_ok(x, y):
            for dx, dy in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                j = idx.get((x + dx, y + dy))
                if j is not None:
                    E.add((min(i, j), max(i, j)))
    return V, sorted(E)


def faces(V, E):
    """faces of the straight-line embedding, each as a list of vertices in counterclockwise order,
    and the index of the outer face"""
    nb = [[] for _ in V]
    for a, b in E:
        nb[a].append(b)
        nb[b].append(a)
    ang = lambda a, b: math.atan2(V[b][1] - V[a][1], V[b][0] - V[a][0])
    for a in range(len(V)):
        nb[a].sort(key=lambda b: ang(a, b))
    pos = [{b: t for t, b in enumerate(nb[a])} for a in range(len(V))]
    seen, F = set(), []
    for a, b in E:
        for u, v in ((a, b), (b, a)):
            if (u, v) in seen:
                continue
            cyc = []
            while (u, v) not in seen:
                seen.add((u, v))
                cyc.append(u)
                t = pos[v][u]                  # next half-edge: previous neighbour of v in CCW order
                w = nb[v][(t - 1) % len(nb[v])]
                u, v = v, w
            F.append(cyc)
    area = lambda c: sum(V[c[i]][0] * V[c[(i + 1) % len(c)]][1] - V[c[(i + 1) % len(c)]][0] * V[c[i]][1]
                         for i in range(len(c)))
    A = [area(c) for c in F]
    outer = min(range(len(F)), key=lambda i: A[i])   # the outer face is traced clockwise (negative area)
    assert all(A[i] > 0 for i in range(len(F)) if i != outer), "embedding not as expected"
    return F, outer


def kasteleyn(V, E):
    """dict (a,b) -> +1 meaning edge oriented a -> b; every bounded face gets an odd number of
    clockwise edges"""
    F, outer = faces(V, E)
    n = len(V)
    assert len(V) - len(E) + len(F) == 2, "not a connected plane graph"
    # spanning tree by BFS, oriented arbitrarily (low -> high)
    adj = [[] for _ in V]
    for a, b in E:
        adj[a].append(b)
        adj[b].append(a)
    orient = {}
    seen = [False] * n
    seen[0] = True
    stack = [0]
    while stack:
        a = stack.pop()
        for b in adj[a]:
            if not seen[b]:
                seen[b] = True
                orient[(min(a, b), max(a, b))] = (min(a, b), max(a, b))
                stack.append(b)
    # faces of each edge
    efaces = {}
    for fi, c in enumerate(F):
        for i in range(len(c)):
            a, b = c[i], c[(i + 1) % len(c)]
            efaces.setdefault((min(a, b), max(a, b)), []).append(fi)
    free = [sum(1 for i in range(len(c)) if (min(c[i], c[(i + 1) % len(c)]), max(c[i], c[(i + 1) % len(c)]))
                not in orient) for c in F]
    queue = [fi for fi in range(len(F)) if fi != outer and free[fi] == 1]
    done = 0
    while queue:
        fi = queue.pop()
        if free[fi] != 1:
            continue
        c = F[fi]
        cw, last = 0, None
        for i in range(len(c)):
            a, b = c[i], c[(i + 1) % len(c)]      # counterclockwise step a -> b
            e = (min(a, b), max(a, b))
            if e in orient:
                cw += orient[e] == (b, a)
            else:
                last = (a, b, e)
        a, b, e = last
        orient[e] = (a, b) if cw % 2 == 1 else (b, a)   # (b, a) is clockwise
        done += 1
        for fj in efaces[e]:
            free[fj] -= 1
            if fj != outer and free[fj] == 1:
                queue.append(fj)
    assert len(orient) == len(E), "orientation incomplete"
    for fi, c in enumerate(F):           # check the Kasteleyn condition on every bounded face
        if fi == outer:
            continue
        cw = sum(orient[(min(c[i], c[(i + 1) % len(c)]), max(c[i], c[(i + 1) % len(c)]))] == (c[(i + 1) % len(c)], c[i])
                 for i in range(len(c)))
        assert cw % 2 == 1
    return orient


def primes_below(limit, count):
    out, c = [], limit - 1
    while len(out) < count:
        if c % 2 and all(c % q for q in range(3, int(c ** 0.5) + 1, 2)):
            out.append(c)
        c -= 1
    return out


def count_matchings(seq, n, exe=None):
    V, E = graph(seq, n)
    if len(V) % 2:
        return 0
    orient = kasteleyn(V, E)
    deg = [0] * len(V)
    for a, b in E:
        deg[a] += 1
        deg[b] += 1
    bits = sum(math.log2(d) for d in deg) / 4 + 4
    primes = primes_below(2 ** 30, int(bits // 29) + 2)
    exe = exe or os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pfb')
    inp = f"{len(V)} {len(E)} {len(primes)}\n" + " ".join(map(str, primes)) + "\n" + \
        "\n".join(f"{a} {b}" for (a, b) in orient.values()) + "\n"
    res = list(map(int, subprocess.run([exe], input=inp, capture_output=True, text=True, check=True).stdout.split()))
    M = math.prod(primes)
    val = 0
    for r, p in zip(res, primes):
        Mp = M // p
        val += r * Mp * pow(Mp, -1, p)
    val %= M
    if val > M // 2:
        val -= M
    return abs(val)


def brute(seq, n):
    V, E = graph(seq, n)
    adj = [set() for _ in V]
    for a, b in E:
        adj[a].add(b)
        adj[b].add(a)
    from functools import lru_cache

    @lru_cache(maxsize=None)
    def go(mask):
        if mask == (1 << len(V)) - 1:
            return 1
        v = (~mask & (mask + 1)).bit_length() - 1
        return sum(go(mask | 1 << v | 1 << w) for w in adj[v] if not mask >> w & 1)
    return go(0)


PUBLISHED = {
    'A071104': [448, 1018368, 32505856000, 21457409146880000, 217683729041040447897600],
    'A071103': [12, 168, 4224, 206848, 20316160, 4053794816, 1651951796224, 1376451119022080,
                2342575493674434560, 8125862822063095414784, 57307393009149041432330240],
}


def selftest():
    ok = True
    for n in (1, 2, 3):
        V, E = graph('A071104', n)
        good = len(V) == 8 * n * n + 16 * n + 6
        V2, E2 = graph('A071103', n)
        good &= len(E2) == 6 * n * n + 12 * n + 1
        ok &= good
    print(f"  [{' ok ' if ok else 'FAIL'}] vertex count 8n^2+16n+6 (A071104) and edge count 6n^2+12n+1 (A071103), n = 1..3")
    for seq, ns in (('A071104', (1,)), ('A071103', (1, 2, 3))):
        for n in ns:
            b, k = brute(seq, n), count_matchings(seq, n)
            good = b == k
            ok &= good
            print(f"  [{' ok ' if good else 'FAIL'}] {seq} n={n}: brute force {b}, Kasteleyn {k}")
    for seq, vals in PUBLISHED.items():
        for n, v in enumerate(vals, 1):
            k = count_matchings(seq, n)
            good = k == v
            ok &= good
            print(f"  [{' ok ' if good else 'FAIL'}] {seq}({n}) = {k}  (published {v})")
    print("All tests passed." if ok else "SELFTEST FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        sys.exit(selftest())
    if sys.argv[1] == "terms":
        seq, a, b = sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
        for n in range(a, b + 1):
            print(n, count_matchings(seq, n), flush=True)
