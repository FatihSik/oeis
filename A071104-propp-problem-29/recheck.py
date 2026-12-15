#!/usr/bin/env python3
"""Second, independent run of aztec.py's counts: vertices renumbered column by column (so the banded
elimination in pfb.c runs in a different order) and a different set of primes (below 2^29).
  python3 recheck.py A071104 39 [first_n]     compares with b071104.txt
"""
import sys, math, subprocess, hashlib, aztec


def count2(seq, n):
    V, E = aztec.graph(seq, n)
    order = sorted(range(len(V)), key=lambda i: (V[i][0], V[i][1]))
    new = {old: t for t, old in enumerate(order)}
    V2 = [V[o] for o in order]
    E2 = sorted((min(new[a], new[b]), max(new[a], new[b])) for a, b in E)
    orient = aztec.kasteleyn(V2, E2)
    deg = [0] * len(V2)
    for a, b in E2:
        deg[a] += 1
        deg[b] += 1
    bits = sum(math.log2(d) for d in deg) / 4 + 4
    primes = aztec.primes_below(2 ** 29, int(bits // 28) + 3)
    inp = f"{len(V2)} {len(E2)} {len(primes)}\n" + " ".join(map(str, primes)) + "\n" + \
        "\n".join(f"{a} {b}" for (a, b) in orient.values()) + "\n"
    res = list(map(int, subprocess.run(['./pfb'], input=inp, capture_output=True, text=True, check=True).stdout.split()))
    M = math.prod(primes)
    val = sum(r * (M // p) * pow(M // p, -1, p) for r, p in zip(res, primes)) % M
    return abs(val - M if val > M // 2 else val)


if __name__ == "__main__":
    seq, N = sys.argv[1], int(sys.argv[2])
    first = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    fn = 'b0' + seq[2:] + '.txt'
    vals = {int(l.split()[0]): int(l.split()[1]) for l in open(fn)}
    bad = [n for n in range(first, N + 1) if count2(seq, n) != vals[n]]
    print(seq, f"n = {first}..{N}:", "all agree" if not bad else f"MISMATCH {bad}")
    print(fn, "sha256", hashlib.sha256(open(fn, 'rb').read()).hexdigest()[:16])
