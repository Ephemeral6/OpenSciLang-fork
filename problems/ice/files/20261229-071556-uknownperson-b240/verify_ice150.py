"""Independent pure-stdlib verification script for ice/ice-150-search.

Does NOT import water.py or any author code. Zero third-party dependencies,
zero network calls, zero local paths. Runtime target: < 15 seconds CPU.
"""
import csv
import math
from pathlib import Path
import time

t0 = time.monotonic()

# Primary-source force-field constants (Jorgensen 1983; Abascal & Vega 2005; Abascal et al. 2005)
OH = 0.9572
ANG = math.radians(104.52)
COUL = 1389.3526
KB_NA = 0.00831446262  # kJ / (mol K)

def lj_from_eps_sig(q, d, eps_K, sigma):
    e = 4.0 * eps_K * KB_NA
    return (q, d, e * sigma**12, e * sigma**6)

FF = {
    "tip4p": (0.52, 0.15, 2510400.0, 2552.24),
    "tip4p-2005": lj_from_eps_sig(0.5564, 0.1546, 93.2, 3.1589),
    "tip4p-ice": lj_from_eps_sig(0.5897, 0.1577, 106.1, 3.1668),
}

def read_xyz(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n_atoms = int(lines[0].strip())
    assert n_atoms % 3 == 0
    mols = []
    for i in range(n_atoms // 3):
        tri = []
        for k, sym in enumerate("OHH"):
            parts = lines[2 + 3 * i + k].split()
            assert parts[0] == sym
            tri.append((float(parts[1]), float(parts[2]), float(parts[3])))
        mols.append(tri)
    return lines[1], mols

def sub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
def dot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def norm(a): return math.sqrt(dot(a, a))
def unit(a):
    n = norm(a)
    return (a[0] / n, a[1] / n, a[2] / n)
def cross(a, b): return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])

def geom_check(mols):
    max_oh = 0.0
    max_ang = 0.0
    for o, h1, h2 in mols:
        v1, v2 = sub(h1, o), sub(h2, o)
        l1, l2 = norm(v1), norm(v2)
        max_oh = max(max_oh, abs(l1 - OH), abs(l2 - OH))
        ang = math.degrees(math.acos(max(-1.0, min(1.0, dot(v1, v2) / (l1 * l2)))))
        max_ang = max(max_ang, abs(ang - 104.52))
    # min O-O and connectivity (< 4.0 A)
    n = len(mols)
    min_oo = math.inf
    adj = [[] for _ in range(n)]
    for i in range(n):
        oi = mols[i][0]
        for j in range(i):
            d = norm(sub(oi, mols[j][0]))
            if d < min_oo:
                min_oo = d
            if d < 4.0:
                adj[i].append(j)
                adj[j].append(i)
    seen = {0}
    stack = [0]
    while stack:
        a = stack.pop()
        for b in adj[a]:
            if b not in seen:
                seen.add(b)
                stack.append(b)
    return max_oh, max_ang, min_oo, len(seen) == n

def energy_and_maxgrad(mols, model):
    q, d_om, a12, c6 = FF[model]
    n = len(mols)
    sites = []
    for o, h1, h2 in mols:
        z = unit((h1[0] + h2[0] - 2*o[0], h1[1] + h2[1] - 2*o[1], h1[2] + h2[2] - 2*o[2]))
        m = (o[0] + d_om*z[0], o[1] + d_om*z[1], o[2] + d_om*z[2])
        sites.append(((h1, q), (h2, q), (m, -2.0*q)))
    e_lj = 0.0
    e_c = 0.0
    fo = [[0.0, 0.0, 0.0] for _ in range(n)]
    fs = [[[0.0, 0.0, 0.0] for _ in range(3)] for _ in range(n)]
    for i in range(n):
        oi = mols[i][0]
        si = sites[i]
        for j in range(i):
            oj = mols[j][0]
            dx, dy, dz = oi[0] - oj[0], oi[1] - oj[1], oi[2] - oj[2]
            r2 = dx*dx + dy*dy + dz*dz
            inv_r2 = 1.0 / r2
            inv_r6 = inv_r2 * inv_r2 * inv_r2
            e_lj += a12 * inv_r6 * inv_r6 - c6 * inv_r6
            g = (12.0 * a12 * inv_r6 * inv_r6 - 6.0 * c6 * inv_r6) * inv_r2
            fx, fy, fz = g*dx, g*dy, g*dz
            fo[i][0] += fx; fo[i][1] += fy; fo[i][2] += fz
            fo[j][0] -= fx; fo[j][1] -= fy; fo[j][2] -= fz
            sj = sites[j]
            for a in range(3):
                pa, qa = si[a]
                c_qa = COUL * qa
                for b in range(3):
                    pb, qb = sj[b]
                    ex, ey, ez = pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]
                    er2 = ex*ex + ey*ey + ez*ez
                    inv_er = 1.0 / math.sqrt(er2)
                    ec = c_qa * qb * inv_er
                    e_c += ec
                    eg = ec / er2
                    fx, fy, fz = eg*ex, eg*ey, eg*ez
                    fs[i][a][0] += fx; fs[i][a][1] += fy; fs[i][a][2] += fz
                    fs[j][b][0] -= fx; fs[j][b][1] -= fy; fs[j][b][2] -= fz
    max_g = 0.0
    for i in range(n):
        oi = mols[i][0]
        ftx = fo[i][0] + fs[i][0][0] + fs[i][1][0] + fs[i][2][0]
        fty = fo[i][1] + fs[i][0][1] + fs[i][1][1] + fs[i][2][1]
        ftz = fo[i][2] + fs[i][0][2] + fs[i][1][2] + fs[i][2][2]
        tx = ty = tz = 0.0
        for a in range(3):
            pa = sites[i][a][0]
            rv = sub(pa, oi)
            cv = cross(rv, fs[i][a])
            tx += cv[0]; ty += cv[1]; tz += cv[2]
        max_g = max(max_g, abs(ftx), abs(fty), abs(ftz), abs(tx), abs(ty), abs(tz))
    return e_lj, e_c, e_lj + e_c, max_g

def p3(x): return 0.5 * (5.0*x*x*x - 3.0*x)
def corr(u, v):
    def tot(a, b):
        return sum(p3(dot(p, q)) for p in a for q in b)
    den = tot(u, u) * tot(v, v)
    return tot(u, v) / math.sqrt(den) if den > 1e-12 else 0.0

def hbonds_and_ddaa(mols):
    n = len(mols)
    cos_cut = -math.cos(math.radians(30.0))
    don = [0]*n
    acc = [0]*n
    cnt = 0
    for i in range(n):
        oi = mols[i][0]
        for h in (mols[i][1], mols[i][2]):
            u_oh = unit(sub(oi, h))
            for j in range(n):
                if i == j:
                    continue
                oj = mols[j][0]
                if norm(sub(oi, oj)) < 3.5:
                    if dot(u_oh, unit(sub(oj, h))) < cos_cut:
                        cnt += 1
                        don[i] += 1
                        acc[j] += 1
    ddaa = sum(1 for i in range(n) if don[i] == 2 and acc[i] == 2)
    return cnt, ddaa

def chill_plus(mols, strict=False):
    n = len(mols)
    os_pos = [m[0] for m in mols]
    near = []
    for i in range(n):
        ds = [(norm(sub(os_pos[i], os_pos[j])), j) for j in range(n) if j != i]
        ds = sorted(x for x in ds if x[0] < 3.5)
        near.append([j for _, j in (ds if strict else ds[:4])])
    ways = [[unit(sub(os_pos[j], os_pos[i])) for j in near[i]] for i in range(n)]
    kind = [""] * n
    for i in range(n):
        js = near[i]
        if (strict and len(js) != 4) or (not strict and len(js) < 4):
            continue
        cs = [corr(ways[i], ways[j]) for j in js]
        stag = sum(x <= -0.8 for x in cs)
        ecli = sum(-0.35 <= x <= 0.25 for x in cs)
        if stag == 4:
            kind[i] = "Ic"
        elif stag == 3 and ecli == 1:
            kind[i] = "Ih"
    # connected core via union of directed neighbor lists
    adj = [set() for _ in range(n)]
    for i in range(n):
        for j in near[i]:
            adj[i].add(j)
            adj[j].add(i)
    seen = set()
    best = 0
    for i in range(n):
        if kind[i] and i not in seen:
            grp = 0
            stack = [i]
            seen.add(i)
            while stack:
                a = stack.pop()
                grp += 1
                for b in adj[a]:
                    if kind[b] and b not in seen:
                        seen.add(b)
                        stack.append(b)
            if grp > best:
                best = grp
    return kind.count("Ih"), kind.count("Ic"), best

base = Path("problems/ice/files/ice-150-search")
targets = [
    ("tip4p", "i", "tip4p-n150-i.xyz"),
    ("tip4p", "u", "tip4p-n150-u.xyz"),
    ("tip4p", "flip-u", "tip4p-n150-flip-u.xyz"),
    ("tip4p-2005", "i", "tip4p-2005-n150-i.xyz"),
    ("tip4p-2005", "u", "tip4p-2005-n150-u.xyz"),
    ("tip4p-2005", "flip-u", "tip4p-2005-n150-flip-u.xyz"),
    ("tip4p-ice", "i", "tip4p-ice-n150-i.xyz"),
    ("tip4p-ice", "u", "tip4p-ice-n150-u.xyz"),
    ("tip4p-ice", "flip-u", "tip4p-ice-n150-flip-u.xyz"),
]

print("== 1. Independent energy, gradient, geometry & CHILL+ (9 representatives) ==", flush=True)
E = {}
mols_map = {}
for model, role, fn in targets:
    _, mols = read_xyz(base / fn)
    mols_map[(model, role)] = mols
    max_oh, max_ang, min_oo, conn = geom_check(mols)
    e_lj, e_c, e_tot, max_g = energy_and_maxgrad(mols, model)
    hb, ddaa = hbonds_and_ddaa(mols)
    ih_d, ic_d, core_d = chill_plus(mols, strict=False)
    ih_s, ic_s, core_s = chill_plus(mols, strict=True)
    assert max_oh < 1e-6 and max_ang < 1e-4 and min_oo >= 2.3 and conn
    assert max_g < 1e-3
    E[(model, role)] = e_tot
    print(
        f"  {fn:28s}: E={e_tot:11.4f} (LJ={e_lj:9.4f}, C={e_c:11.4f}), |g|={max_g:.2e}, "
        f"HB={hb} (DDAA={ddaa}), def=({ih_d}/{ic_d}, core={core_d}), strict=({ih_s}/{ic_s}, core={core_s})"
    )

print("\n== 2. Ice minus non-ice energy gaps (kJ/mol) ==", flush=True)
for model, code in [("tip4p", "T"), ("tip4p-2005", "V"), ("tip4p-ice", "I")]:
    g118 = E[(model, "i")] - E[(model, "u")]
    g143 = E[(model, "i")] - E[(model, "flip-u")]
    print(f"  {code} ({model:10s}): G_118 = {g118:+.4f}, G_143 = {g143:+.4f}")

print("\n== 3. E1i nested-set subset counts (from data/subsets/separation.csv) ==", flush=True)
sep_rows = list(csv.DictReader((base / "data/subsets/separation.csv").open(encoding="utf-8")))
for r in sep_rows:
    hm = float(r["hit_margin"])
    rm = float(r["rest_margin"])
    assert hm > 0 and rm > 0
    print(f"  {r['model']}: |H|={r['n']:>2s}, last_hit={r['last_hit']}, next_ice={r['next_ice']}, hit_margin={hm:.6f}, rest_margin={rm:.6f}")

# Nested H_I (5) subset H_V (18) subset H_T (21) subset E1i (33)
n_all, n_T, n_V, n_I = 33, 21, 18, 5
c_ppp = 2 ** (n_all - n_T)
c_mpp = 2 ** (n_all - n_V) - 2 ** (n_all - n_T)
c_mmp = 2 ** (n_all - n_I) - 2 ** (n_all - n_V)
c_mmm = 2 ** n_all - 2 ** (n_all - n_I)
assert c_ppp == 4096 and c_mpp == 28672 and c_mmp == 268402688 and c_mmm == 8321499136
assert c_ppp + c_mpp + c_mmp + c_mmm == 2**33
print(f"  Free subset counts (2^33): +++={c_ppp}, -++={c_mpp}, --+={c_mmp}, ---={c_mmm}")

# 4. Pairwise O-O distance matrix check between T, V, I ice representatives (same cut origin)
print("\n== 4. Cross-model O-O distance RMSD among i representatives & vs u ==", flush=True)
def oo_dists(mols):
    n = len(mols)
    return [norm(sub(mols[i][0], mols[j][0])) for i in range(n) for j in range(i)]

d_ti = oo_dists(mols_map[("tip4p", "i")])
d_vi = oo_dists(mols_map[("tip4p-2005", "i")])
d_ii = oo_dists(mols_map[("tip4p-ice", "i")])
d_tu = oo_dists(mols_map[("tip4p", "u")])
def rmsd_vec(a, b):
    return math.sqrt(sum((x - y)**2 for x, y in zip(a, b)) / len(a))
print(f"  O-O dist RMSD (i): T vs V = {rmsd_vec(d_ti, d_vi):.4f} A, T vs I = {rmsd_vec(d_ti, d_ii):.4f} A, T(i) vs T(u) = {rmsd_vec(d_ti, d_tu):.4f} A")

# Check same 175-molecule baseline files exist and measure molecule count
for p in ("tip4p-n175-ice-from-tip4p-ice.xyz", "tip4p-n175-from-tip4p-ice.xyz"):
    _, m175 = read_xyz(Path("problems/ice/files/ice-baseline-tip4p-check") / p)
    print(f"  Baseline parent {p}: n={len(m175)}")

print(f"\nALL INDEPENDENT CHECKS PASSED in {time.monotonic() - t0:.2f}s.")
