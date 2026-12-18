#!/usr/bin/env python3
"""Checks for stoep (run from this folder after building ./stoep):
  1. ./stoep selftest  (Levinson recursion against Gaussian elimination, random rows with zeros
     and negative entries);
  2. an independent brute force in Python for n <= 7: every allowed first row, exact determinants
     (Bareiss) and permanents (Ryser); the extremes and their lexicographically first rows must agree
     exactly with ./stoep, for all seven value sets;
  3. every published term of the 37 OEIS sequences up to the given limits;
  4. every first row that ./stoep reports is recomputed exactly in Python.
  python3 check.py [threads] [det_limit] [perm_limit]
"""
import itertools, subprocess, sys

T = sys.argv[1] if len(sys.argv) > 1 else "4"
DLIM = int(sys.argv[2]) if len(sys.argv) > 2 else 11
PLIM = int(sys.argv[3]) if len(sys.argv) > 3 else 9

def primes(k):
    out, x = [], 2
    while len(out) < k:
        if all(x % d for d in range(2, int(x ** 0.5) + 1)):
            out.append(x)
        x += 1
    return out

def rows(set_, n):
    if set_ == "int1": vals, fix = list(range(1, n + 1)), None
    elif set_ == "int0": vals, fix = list(range(n)), None
    elif set_ == "prime": vals, fix = primes(n), None
    elif set_ in ("d1int", "d0int"): vals, fix = list(range(1, n)), int(set_[1])
    else: vals, fix = primes(n - 1), int(set_[1])
    for p in itertools.permutations(sorted(vals)):
        yield (list(p) if fix is None else [fix] + list(p))

def mat(r):
    n = len(r)
    return [[r[abs(i - j)] for j in range(n)] for i in range(n)]

def det(r):
    a = mat(r); n = len(a); sign = 1; prev = 1
    if n == 0: return 1
    for k in range(n - 1):
        if a[k][k] == 0:
            for i in range(k + 1, n):
                if a[i][k]:
                    a[k], a[i] = a[i], a[k]; sign = -sign; break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) // prev
        prev = a[k][k]
    return sign * a[n - 1][n - 1]

def perm(r):
    a = mat(r); n = len(a); total = 0
    for mask in range(1, 1 << n):
        cols = [j for j in range(n) if mask >> j & 1]
        p = 1
        for i in range(n):
            p *= sum(a[i][j] for j in cols)
        total += (-1) ** len(cols) * p
    return (-1) ** n * total

def run(mode, set_, n):
    out = subprocess.run(["./stoep", mode, set_, str(n), T], capture_output=True, text=True, check=True).stdout
    return dict(t.split("=", 1) for t in out.split() if "=" in t)

SETS = ["int1", "prime", "int0", "d1int", "d0int", "d1prime", "d0prime"]
ok = True

# 1
r = subprocess.run(["./stoep", "selftest"], capture_output=True, text=True)
print(r.stdout.strip()); ok &= r.returncode == 0

# 2
bad = 0
for set_ in SETS:
    for n in range(1, 8):
        rs = list(rows(set_, n))
        ds = [(det(x), x) for x in rs]
        mn = min(ds, key=lambda t: t[0]); mx = max(ds, key=lambda t: t[0])
        first = lambda val: min(x for d, x in ds if d == val)
        nz = [(abs(d), x) for d, x in ds if d]
        f = run("det", set_, n)
        exp = {"mindet": str(mn[0]), "maxdet": str(mx[0]), "wmin": ",".join(map(str, first(mn[0]))),
               "wmax": ",".join(map(str, first(mx[0])))}
        if nz:
            m = min(a for a, _ in nz)
            exp["minabsnz"] = str(m)
            exp["wminabs"] = ",".join(map(str, min(x for a, x in nz if a == m)))
        exp["maxabs"] = str(max(abs(mn[0]), mx[0]))
        exp["leaves"] = str(len(rs))
        for k, v in exp.items():
            if f.get(k) != v:
                bad += 1; print(f"  det {set_} n={n}: {k} = {f.get(k)}, brute force {v}")
        if n <= 6:
            ps = [(perm(x), x) for x in rs]
            pmn = min(p for p, _ in ps); pmx = max(p for p, _ in ps)
            g = run("perm", set_, n)
            exp = {"minperm": str(pmn), "maxperm": str(pmx),
                   "wmin": ",".join(map(str, min(x for p, x in ps if p == pmn))),
                   "wmax": ",".join(map(str, min(x for p, x in ps if p == pmx)))}
            for k, v in exp.items():
                if g.get(k) != v:
                    bad += 1; print(f"  perm {set_} n={n}: {k} = {g.get(k)}, brute force {v}")
print(f"brute force (all seven sets, det n <= 7, perm n <= 6, values and first rows): {'ok' if not bad else 'FAIL'}")
ok &= not bad

# 3: published terms (data as of Dec 2026); (offset, terms)
PUB = {
 "A350953": ("det", "int1", "mindet", 0, "1,1,-3,-12,-100,-1749,-47600,-800681,-39453535,-1351201968,-66984136299,-2938096403400,-235011452211680"),
 "A350954": ("det", "int1", "maxdet", 0, "1,1,3,15,100,3091,49375,1479104,43413488,1539619328,64563673460,2877312739624,252631974548628"),
 "A356865": ("det", "int1", "minabsnz", 0, "1,1,3,8,12,3,13,19,5,5,1,3,1"),
 "A350955": ("det", "prime", "mindet", 0, "1,2,-5,-35,-435,-87986,-7186995,-496722800,-68316404507,-9102428703537,-3721326642272925,-488684390484513105,-195315251884652232704"),
 "A350956": ("det", "prime", "maxdet", 0, "1,2,5,64,1107,160160,5713367,889747443,62837596341,11671262491586,3090090680653053,635672008069583520,278356729040728193703"),
 "A348891": ("det", "prime", "minabsnz", 0, "1,2,5,12,11,22,84,1368,73,589,15057,2520,28209"),
 "A358323": ("det", "int0", "mindet", 0, "1,0,-1,-7,-60,-1210,-34020,-607332,-30448441,-1093612784,-55400732937,-2471079070511,-197500419383964"),
 "A358324": ("det", "int0", "maxdet", 0, "1,0,1,8,63,2090,36875,1123653,34292912,1246207300,53002204560,2418538080316,215120941720912"),
 "A358325": ("det", "int0", "minabsnz", 2, "1,3,12,2,11,10,5,4,1,4,1"),
 "A374239": ("det", "d1int", "mindet", 0, "1,1,0,-1,1,-545,-13805,-301184,-18551951,-352513176,-31451535983,-1209153784888,-87868166035113,-4204963833160760,-664087819207293468"),
 "A374240": ("det", "d1int", "maxdet", 0, "1,1,0,0,40,256,12232,526773,8684025,768561384,28938090375,1273675677456,73821863714933,7601760995500947,527066887623562528"),
 "A374241": ("det", "d1int", "maxabs", 0, "1,1,0,1,40,545,13805,526773,18551951,768561384,31451535983,1273675677456,87868166035113,7601760995500947,664087819207293468"),
 "A374242": ("det", "d1int", "minabsnz", 3, "1,1,3,9,3,1,5,9,1,1,1,1"),
 "A374279": ("det", "d0int", "mindet", 0, "1,0,-1,4,-44,-946,-8281,-592100,-25369920,-511563816,-55400732937,-1625098195476"),
 "A374280": ("det", "d0int", "maxdet", 0, "1,0,-1,8,28,282,27495,581268,17344692,1246207300,33366771123"),
 "A374281": ("det", "d0int", "maxabs", 0, "1,0,1,8,44,946,27495,592100,25369920,1246207300,55400732937"),
 "A374282": ("det", "d0int", "minabsnz", 2, "1,4,12,2,13,16,21,4,1"),
 "A374340": ("det", "d1prime", "mindet", 0, "1,1,-3,8,-21,-12167,-1708047,-116428560,-33081320935,-1098860747703,-579469550006151"),
 "A374341": ("det", "d1prime", "maxdet", 0, "1,1,-3,15,259,1608,1582152,157042600,11778545664,3336975844504,440384712302421"),
 "A374342": ("det", "d1prime", "maxabs", 0, "1,1,3,15,259,12167,1708047,157042600,33081320935,3336975844504,579469550006151"),
 "A374343": ("det", "d1prime", "minabsnz", 0, "1,1,3,8,7,32,81,504,327,95"),
 "A374386": ("det", "d0prime", "mindet", 0, "1,0,-4,24,-324,-15164,-1453072,-161765904,-37905894000,-1376219654680,-718058901423168,-163742479201610036"),
 "A374387": ("det", "d0prime", "maxdet", 0, "1,0,-4,36,129,3340,2287607,162104000,16943055268,4059346088384,474967482901952,221630954408019520"),
 "A374388": ("det", "d0prime", "maxabs", 0, "1,0,4,36,324,15164,2287607,162104000,37905894000,4059346088384,718058901423168,221630954408019520"),
 "A374389": ("det", "d0prime", "minabsnz", 2, "4,24,116,192,1079,664,720,216,1100,62272"),
 "A351019": ("perm", "int1", "minperm", 0, "1,1,5,36,480,9991,296913,12099604,637590728,43090005714,3550491371994,359557627057876"),
 "A351020": ("perm", "int1", "maxperm", 0, "1,1,5,64,1650,66731,3968777,323676148,34890266414,4780256317586,814873637329516,168491370685328792"),
 "A351021": ("perm", "prime", "minperm", 0, "1,2,13,166,4009,169469,10949857,1078348288,138679521597,24402542896843,5348124003487173"),
 "A351022": ("perm", "prime", "maxperm", 0, "1,2,13,289,13814,1795898,265709592,70163924440,20610999526800,9097511018219760,6845834489829830144"),
 "A358326": ("perm", "int0", "minperm", 0, "1,0,1,4,34,744,17585,688202,33248174,2144597292,169696358796,16521881847592"),
 "A358327": ("perm", "int0", "maxperm", 0, "1,0,1,12,304,12696,778785,64118596,7014698888,965862895732,166105870928994,34460169208369298"),
 "A374278": ("perm", "d1int", "maxperm", 0, "1,1,2,18,389,14284,798322,62490160,6519511313,873036867840,145856387327074"),
 "A374283": ("perm", "d0int", "maxperm", 0, "1,0,1,8,256,9978,600052,49036950,5286564352,725724599636,123644111680896,25600016001745972,6330937177840775168,1843186356275786017438,624025665340634839255296,243093722606431469435046738"),
 "A374345": ("perm", "d1prime", "maxperm", 0, "1,1,5,59,2454,177998,36960008,7670953632,2822399976144,1061085324952592,598646324654443008"),
 "A374390": ("perm", "d0prime", "maxperm", 0, "1,0,4,36,1936,144260,31972988,6800311204,2560967581304,975834087080060,557171087172087364"),
}
cache = {}
checked = bad = 0; skipped = []
for a, (mode, set_, key, off, data) in PUB.items():
    lim = DLIM if mode == "det" else PLIM
    for i, v in enumerate(data.split(",")):
        n = off + i
        if n < 1: continue
        if n > lim: skipped.append(f"{a}({n})"); continue
        if (mode, set_, n) not in cache: cache[(mode, set_, n)] = run(mode, set_, n)
        got = cache[(mode, set_, n)].get(key)
        checked += 1
        if got != v:
            bad += 1; print(f"  {a}({n}): {got}, published {v}")
print(f"published terms: {checked} checked, {'all agree' if not bad else str(bad) + ' DISAGREE'}"
      f" (det n <= {DLIM}, perm n <= {PLIM}; {len(skipped)} larger terms left for the AWS run)")
ok &= not bad

# 4: recompute the reported rows exactly
bad = 0
for (mode, set_, n), f in cache.items():
    if mode == "det":
        for wk, vk in (("wmin", "mindet"), ("wmax", "maxdet"), ("wminabs", "minabsnz"), ("wmaxabs", "maxabs")):
            if f.get(wk, "-") == "-": continue
            d = det([int(x) for x in f[wk].split(",")])
            if (abs(d) if vk in ("minabsnz", "maxabs") else d) != int(f[vk]): bad += 1; print(f"  {mode} {set_} {n} {wk}")
    elif n <= 9:
        for wk, vk in (("wmin", "minperm"), ("wmax", "maxperm")):
            if perm([int(x) for x in f[wk].split(",")]) != int(f[vk]): bad += 1; print(f"  {mode} {set_} {n} {wk}")
print(f"reported first rows recomputed exactly: {'ok' if not bad else 'FAIL'}")
ok &= not bad
print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
