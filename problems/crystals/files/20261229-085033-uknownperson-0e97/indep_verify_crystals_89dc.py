"""Independent verification script for crystals/20261229-034535-gavinnull-89dc.
Does NOT import or execute any author code.
Checks:
  1. JSON audit vs markdown tables (counts, min lower bounds, volume bounds, residual box containment in R).
  2. Symmetry reduction (9 -> 5 slices, p3m1 fundamental domain F, 9R/FCC slice mapping).
  3. Mathematical lemmas: mu_k same-sign, tail2d Voronoi bound, Poisson summation & Bessel K_nu bound,
     n>40 ring tail, |z|>ZMAX remainder, phi/phi'/phi'' unimodality & extrema.
  4. Independent direct energy cross-checks vs crystal.py reported values, 9R, FCC, AA/BB minima, BCC.
  5. Independent 60-digit mpmath.iv outward-rounded point bounds for 9R and FCC.
  6. High-precision floating-point margin audit (fourier_corr, x**(1/6), math.exp, ||Hy||_F) and dEt/dlam FD check.
  7. Monotonicity check for comp_bb lemma and random counterexample search (min h_k >= 0.625).
"""
import warnings
warnings.filterwarnings("ignore")
import json, os, math, sys, time
import numpy as np

t0 = time.time()
BASE = os.path.join("problems", "crystals", "files", "20261229-034535-gavinnull-89dc")
T1 = -8.611063548223
T2 = -8.610749940641

try:
    import mpmath
    HAS_MP = True
    mpmath.mp.dps = 60
except ImportError:
    HAS_MP = False

try:
    from scipy.special import kv as bessel_kv
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False

print(f"Environment: Python {sys.version.split()[0]}, numpy {np.__version__}, mpmath={HAS_MP}, scipy={HAS_SCIPY}")

# 1. JSON AUDIT
print("\n=== 1. JSON AUDIT ===")
NINE_R = {"AB": [(1/3, 1/3), (2/3, 2/3)], "BC": [(2/3, 2/3)]}
RES_U = 1/64
RES_H = (0.78125, 0.84375)
vol_domain = (1.0 / 6.0) * (0.625 ** 3)

for fname in ["run_AB.json", "run_BC.json", "run_BA.json"]:
    p = os.path.join(BASE, fname)
    d = json.load(open(p, encoding="utf-8"))
    vol_sum = d["vol_T2"] + d["vol_T1res"]
    sum_T2 = sum(lv["T2"] for lv in d["levels"])
    sum_T1res = sum(lv["T1res"] for lv in d["levels"])
    sum_FAIL = sum(lv["FAIL"] for lv in d["levels"])
    sum_n = sum(lv["n"] for lv in d["levels"])
    print(f"{fname}: complete={d['complete']} eval={d['evaluated']} (sum_n={sum_n}) "
          f"T2={d['T2']} ({sum_T2}) T1res={d['T1res']} ({sum_T1res}) FAIL={d['FAIL']} ({sum_FAIL})")
    print(f"  minlb_T2={d['minlb_T2']:.10f} (gap above T2 = {d['minlb_T2']-T2:.3e})")
    if d["minlb_T1res"] is not None:
        print(f"  minlb_T1res={d['minlb_T1res']:.10f} (gap above T1 = {d['minlb_T1res']-T1:.3e})")
    print(f"  vol_init={d['vol_initial']:.12f} vol_T2+vol_T1res={vol_sum:.12f} (domain={vol_domain:.12f}, excess={vol_sum-vol_domain:.6e}) vol_T1res={d['vol_T1res']:.6e}")
    print(f"  lam_range={[round(x, 6) for x in d['lam_range']]} sec={d['seconds']} T1={d['T1_target']} T2={d['T2_target']}")
    assert d["complete"] is True and d["FAIL"] == 0
    assert d["T1_target"] == T1 and d["T2_target"] == T2
    assert d["minlb_T2"] > T2
    assert vol_domain <= vol_sum <= d["vol_initial"] + 1e-12
    assert sum_T2 == d["T2"] and sum_T1res == d["T1res"] and sum_n == d["evaluated"]
    res = d.get("residual", [])
    if res:
        assert len(res) == d["T1res"]
        h_lo = [min(c[k]-h[k] for c,h,_ in res) for k in range(2,5)]
        h_hi = [max(c[k]+h[k] for c,h,_ in res) for k in range(2,5)]
        min_res_lb = min(lb for _,_,lb in res)
        max_du = 0.0
        for c, h, lb in res:
            assert lb > T1
            best = min(max(abs((c[k]-s[k])-round(c[k]-s[k]))+h[k] for k in range(2)) for s in NINE_R[d["slice"]])
            max_du = max(max_du, best)
            assert all(c[k]-h[k] >= RES_H[0] and c[k]+h[k] <= RES_H[1] for k in (2,3,4))
        assert max_du <= RES_U + 1e-15
        vol_res_chk = sum(float(np.prod([2*x for x in h])) for _,h,_ in res)
        print(f"  residual: n={len(res)}, vol_chk={vol_res_chk:.6e}, h_lo={h_lo}, h_hi={h_hi}, max_du={max_du:.8f} <= {RES_U}, min_lb={min_res_lb:.10f}")

print("\nComp runs:")
for fname in ["comp_AA.json", "comp_AB.json", "test_comp_BA625.json", "comp_BB.json", "comp_BC.json"]:
    p = os.path.join(BASE, fname)
    d = json.load(open(p, encoding="utf-8"))
    tot_eval = sum(r["evaluated"] for r in d["regions"].values())
    tot_fail = sum(r["FAIL"] for r in d["regions"].values())
    assert d["complete"] is True and tot_fail == 0 and d["target"] == T2
    assert d["HMIN"] == 0.625 and d["H"] == 1.25
    row = [f"{fname}: HMIN={d['HMIN']} eval={tot_eval} sec={d['seconds']}"]
    for k in ["1","2","3","12","13","23","123"]:
        r = d["regions"][k]
        assert r["complete"] is True and r["FAIL"] == 0 and r["minlb"] > T2
        row.append(f"K={k}:{r['minlb']:.7f}")
    print("  " + " | ".join(row))
    assert d["regions"]["none"]["initial"] == 0 and d["regions"]["none"]["complete"] is True

print("\nUncov runs:")
for fname in ["uncov_1.json", "uncov_2.json"]:
    d = json.load(open(os.path.join(BASE, fname), encoding="utf-8"))
    for it in d["results"]:
        print(f"  {fname} {it['slice']} k={it['k']}: Emin={it['Emin']:.6f} h={[round(x,4) for x in it['q'][2:]]}")

# 2. SYMMETRY REDUCTION
print("\n=== 2. SYMMETRY REDUCTION ===")
slices = [(x2, c) for x2 in range(3) for c in range(3)]
names = "ABC"
orbits = {}
for x2, c in slices:
    m = ((-x2) % 3, (-c) % 3)
    canon = min((x2, c), m)
    orbits.setdefault(names[canon[0]] + names[canon[1]], []).append(names[x2] + names[c])
print("Mirror orbits (9 -> 5):", orbits)
assert len(orbits) == 5
same = [k for k in orbits if k[0] == k[1]]
diff = [k for k in orbits if k[0] != k[1]]
print("  Gamma==X2 reps:", same, "total slices:", sum(len(orbits[k]) for k in same))
print("  Gamma!=X2 reps:", diff, "total slices:", sum(len(orbits[k]) for k in diff))
assert sum(len(orbits[k]) for k in same) == 3 and sum(len(orbits[k]) for k in diff) == 6

def R120(u): return (-u[0] - u[1], u[0])
def Mref(u): return (u[1], u[0])
def mod1(u): return (u[0] - math.floor(u[0]), u[1] - math.floor(u[1]))

for s in [(0,0), (1/3,1/3), (2/3,2/3)]:
    r = mod1(R120(s)); m = mod1(Mref(s))
    assert all(abs(r[k] - s[k]) < 1e-12 or abs(abs(r[k] - s[k]) - 1) < 1e-12 for k in range(2))
    assert all(abs(m[k] - s[k]) < 1e-12 or abs(abs(m[k] - s[k]) - 1) < 1e-12 for k in range(2))

def in_F_exact(u, tol=1e-12):
    x, y = u
    return (y - x >= -tol) and (y + 2*x >= -tol) and (x + 2*y <= 1 + tol)

def group_3m(u):
    pts = []; cur = u
    for _ in range(3):
        pts.append(cur); pts.append(Mref(cur)); cur = R120(cur)
    return pts

rng = np.random.default_rng(42)
miss = 0
for _ in range(2000):
    u = (float(rng.random()), float(rng.random()))
    found = False
    for g in group_3m(u):
        for dx in range(-2, 3):
            for dy in range(-2, 3):
                if in_F_exact((g[0] + dx, g[1] + dy)):
                    found = True; break
            if found: break
        if found: break
    if not found: miss += 1
print(f"p3m1 fundamental domain F tiling test (2000 random pts): miss={miss}")
assert miss == 0
area_F = 0.5 * abs((1/3)*(2/3) - (-1/3)*(1/3))
print(f"  Area(F) = {area_F:.10f} (expected 1/6 = {1/6:.10f})")
assert abs(area_F - 1/6) < 1e-15

for label, seq in [("9R", [0,1,2,1,2,0,2,0,1]), ("FCC", [0,1,2])]:
    mapped = set(); L = len(seq)
    for p in range(L):
        s0, s1, s2, s3 = [seq[(p+k) % L] for k in range(4)]
        u, x2, c = (s1 - s0) % 3, (s2 - s0) % 3, (s3 - s0) % 3
        if ((-x2) % 3, (-c) % 3) < (x2, c):
            u, x2, c = (-u) % 3, (-x2) % 3, (-c) % 3
        mapped.add((names[x2] + names[c], names[u]))
    print(f"All {label} windows mapped to canonical slices:", sorted(mapped))

nu = 8; wu = 0.75 / nu
n_u_kept = 0
for i in range(nu):
    for j in range(nu):
        cx, cy = -0.375 + (i + 0.5) * wu, (j + 0.5) * wu
        hx = hy = wu / 2
        if not (cy+hy - (cx-hx) < -1e-12 or cy+hy + 2*(cx+hx) < -1e-12 or cx-hx + 2*(cy-hy) > 1 + 1e-12):
            n_u_kept += 1
print(f"bb.py grid: wu={wu}, wh={(1.25-0.625)/round((1.25-0.625)/0.25)}, initial boxes={n_u_kept*8}")
assert n_u_kept * 8 == 288

# 3. MATHEMATICAL LEMMAS
print("\n=== 3. MATHEMATICAL LEMMAS ===")
for i in range(3):
    for j in range(3):
        base = [(k <= j) - (k <= i) for k in (1, 2, 3)]
        for m in range(-50, 51):
            mu = [m + b for b in base]
            assert not (any(x > 0 for x in mu) and any(x < 0 for x in mu))
print("mu_k same-sign check: PASS (all 9 pairs, m in [-50,50])")

def tail2d_indep(P, n):
    rho = 1.0 / math.sqrt(3.0); area = math.sqrt(3.0) / 2.0
    a = P - 2.0 * rho
    return (2.0 * math.pi / area) * (a**(2-n)/(n-2) + rho * a**(1-n)/(n-1))

for P in [8.0, 16.0]:
    M = 120
    g = np.arange(-M, M+1, dtype=float)
    aa, bb = np.meshgrid(g, g, indexing="ij")
    aa = aa.ravel(); bb = bb.ravel()
    max_s6 = max_s12 = 0.0
    for sx, sy in [(0,0), (1/3,1/3), (0.5, 0.0), (0.23, 0.41)]:
        x = aa + sx; y = bb + sy
        r2 = x*x + x*y + y*y
        mask = r2 > P*P
        max_s6 = max(max_s6, float(np.sum(r2[mask]**(-3))))
        max_s12 = max(max_s12, float(np.sum(r2[mask]**(-6))))
    ub6, ub12 = tail2d_indep(P, 6), tail2d_indep(P, 12)
    print(f"tail2d P={P}: n=6 max_direct={max_s6:.6e} <= bound={ub6:.6e} (ratio={ub6/max_s6:.3f}); "
          f"n=12 max_direct={max_s12:.6e} <= bound={ub12:.6e} (ratio={ub12/max_s12:.3f})")
    assert max_s6 <= ub6 and max_s12 <= ub12

if HAS_SCIPY:
    mr2 = mr5 = 0.0
    for x in np.geomspace(4*math.pi, 500.0, 200):
        for nu in (2, 5):
            ek = float(bessel_kv(nu, x))
            bk = math.sqrt(math.pi / (2*x)) * math.exp(-x + nu*nu/(2*x))
            assert ek <= bk * (1 + 1e-14)
            if nu == 2: mr2 = max(mr2, ek / bk)
            else: mr5 = max(mr5, ek / bk)
    print(f"Bessel bound K_nu(x) <= sqrt(pi/(2x))*exp(-x+nu^2/(2x)): PASS (max exact/bound: K2={mr2:.6f}, K5={mr5:.6f})")

def fourier_corr_indep(z, use_mp=False):
    if use_mp and HAS_MP:
        zm = mpmath.mpf(str(z)); s3 = mpmath.sqrt(3); area = s3 / 2; G0 = 4 * mpmath.pi / s3
        t6 = t12 = mpmath.mpf(0)
        for n in range(1, 41):
            glo = n * G0 * s3 / 2; ghi = n * G0; x = glo * zm
            kb = lambda nu: mpmath.sqrt(mpmath.pi / (2*x)) * mpmath.exp(-x + nu*nu/(2*x))
            t6 += 6 * n * mpmath.pi * ghi**2 / (4 * zm**2) * kb(2)
            t12 += 6 * n * mpmath.pi * ghi**5 / (1920 * zm**5) * kb(5)
        return t6 / area, t12 / area
    s3 = math.sqrt(3.0); area = s3 / 2.0; G0 = 4*math.pi/s3
    t6 = t12 = 0.0
    for n in range(1, 41):
        glo = n * G0 * s3 / 2.0; ghi = n * G0; x = glo * z
        kb = lambda nu: math.sqrt(math.pi / (2*x)) * math.exp(-x + nu*nu/(2*x))
        t6 += 6 * n * math.pi * ghi**2 / (4 * z**2) * kb(2)
        t12 += 6 * n * math.pi * ghi**5 / (1920 * z**5) * kb(5)
    return t6 / area, t12 / area

M = 60; g = np.arange(-M, M+1, dtype=float)
aa, bb = np.meshgrid(g, g, indexing="ij"); aa = aa.ravel(); bb = bb.ravel()
for z in [2.0, 2.5, 3.0]:
    mf6 = (math.pi / math.sqrt(3.0)) * z**(-4)
    mf12 = (2*math.pi / (5*math.sqrt(3.0))) * z**(-10)
    max_e6 = max_e12 = 0.0
    for sx, sy in [(0,0), (1/3,1/3), (0.5, 0.0)]:
        x = aa + sx; y = bb + sy; q = x*x + x*y + y*y + z*z
        s6 = float(np.sum(q**(-3))) + (2*math.pi / (math.sqrt(3.0)/2)) * (0.25 * (M*M + z*z)**(-2))
        s12 = float(np.sum(q**(-6)))
        max_e6 = max(max_e6, abs(s6 - mf6)); max_e12 = max(max_e12, abs(s12 - mf12))
    fc6, fc12 = fourier_corr_indep(z)
    print(f"Poisson z={z}: err6={max_e6:.3e} <= fc6={fc6:.3e} (ratio={fc6/max_e6:.2f}); "
          f"err12={max_e12:.3e} <= fc12={fc12:.3e} (ratio={fc12/max_e12:.2f})")
    assert max_e6 <= fc6 and max_e12 <= fc12

if HAS_MP:
    s3 = mpmath.sqrt(3); G0 = 4*mpmath.pi/s3; zm = mpmath.mpf(2)
    def ring(n, kind):
        glo = n*G0*s3/2; ghi = n*G0; x = glo*zm; nu = 2 if kind == 6 else 5
        kb = mpmath.sqrt(mpmath.pi/(2*x))*mpmath.exp(-x+nu*nu/(2*x))
        return 6*n*mpmath.pi*ghi**2/(4*zm**2)*kb if kind == 6 else 6*n*mpmath.pi*ghi**5/(1920*zm**5)*kb
    print(f"Ring n=41 vs n=1 at z=2: f6 ratio={mpmath.nstr(ring(41,6)/ring(1,6), 4)}, f12 ratio={mpmath.nstr(ring(41,12)/ring(1,12), 4)}")
    max_rel = 0.0
    for z in [2.0, 2.5, 3.0, 4.0, 6.0, 8.0, 10.0, 50.0, 99.0]:
        f6_fl, f12_fl = fourier_corr_indep(z, False)
        f6_mp, f12_mp = fourier_corr_indep(z, True)
        if f6_mp > 0 and f6_fl > 0: max_rel = max(max_rel, abs(float((mpmath.mpf(f6_fl) - f6_mp) / f6_mp)))
        if f12_mp > 0 and f12_fl > 0: max_rel = max(max_rel, abs(float((mpmath.mpf(f12_fl) - f12_mp) / f12_mp)))
    print(f"Float64 fourier_corr vs 60-digit mpmath (z in [2,99]): max rel err = {max_rel:.3e} (margin 1e-9)")
    rng_s = np.random.default_rng(123); max_p6 = max_ex = 0.0
    for _ in range(1000):
        x = float(np.exp(rng_s.uniform(-10, 10)))
        max_p6 = max(max_p6, abs(float((mpmath.mpf(x**(1/6)) - mpmath.mpf(x)**(mpmath.mpf(1)/6)) / (mpmath.mpf(x)**(mpmath.mpf(1)/6)))))
        y = float(rng_s.uniform(-5, 5))
        max_ex = max(max_ex, abs(float((mpmath.mpf(math.exp(y)) - mpmath.exp(mpmath.mpf(y))) / mpmath.exp(mpmath.mpf(y)))))
    print(f"Float64 x**(1/6) max rel err={max_p6:.3e}, math.exp max rel err={max_ex:.3e} (margin 1e-13)")

def phi(s): return s**(-6) - 2*s**(-3)
def dphi(s): return 6*s**(-4) - 6*s**(-7)
def ddphi(s): return 42*s**(-8) - 24*s**(-5)
S1 = (7.0/4.0)**(1/3); S2 = (14.0/5.0)**(1/3)
print(f"phi extrema check: phi(1)={phi(1.0)}, dphi(S1)={dphi(S1):.12f} vs 72/49/S1={72/49/S1:.12f}, ddphi(S2)={ddphi(S2):.12f} vs -9/S2^5={-9/S2**5:.12f}")
assert abs(dphi(S1) - 72/49/S1) < 1e-14 and abs(ddphi(S2) - (-9/S2**5)) < 1e-14

# 4. INDEPENDENT DIRECT ENERGY & MP.IV POINT BOUNDS
print("\n=== 4. INDEPENDENT DIRECT ENERGY & OUTWARD-ROUNDED POINT BOUNDS ===")
def direct_A6_A12_float(slice_name, u, h, P=14, Z0=2.0, ZMAX=100.0):
    sites = {"A": 0.0, "B": 1/3, "C": 2/3}
    X2 = sites[slice_name[0]]; C = sites[slice_name[1]]
    steps = [np.array([u[0], u[1], h[0]]), np.array([X2-u[0], X2-u[1], h[1]]), np.array([C-X2, C-X2, h[2]])]
    cz = sum(s[2] for s in steps)
    M_self = 60
    gg = np.arange(-M_self, M_self+1, dtype=float)
    aa, bb = np.meshgrid(gg, gg, indexing="ij"); aa = aa.ravel(); bb = bb.ravel()
    r2_self = aa*aa + aa*bb + bb*bb; mp_ = r2_self > 0
    A6 = 3 * (float(np.sum(r2_self[mp_]**(-3))) + (2*math.pi/(math.sqrt(3)/2))*((M_self-2)**(-4)/4))
    A12 = 3 * float(np.sum(r2_self[mp_]**(-6)))
    mmax = int(math.ceil((ZMAX + cz) / cz)) + 1
    gn = np.arange(-(P+3), P+4, dtype=float)
    an, bn = np.meshgrid(gn, gn, indexing="ij"); an = an.ravel(); bn = bn.ravel()
    for i in range(3):
        for j in range(3):
            base = np.array([(k <= j) - (k <= i) for k in (1, 2, 3)], float)
            for m in range(-mmax, mmax+1):
                if i == j and m == 0: continue
                mu = m + base
                v = mu[0]*steps[0] + mu[1]*steps[1] + mu[2]*steps[2]
                z = v[2]
                if abs(z) > ZMAX: continue
                if abs(z) < Z0:
                    sx = v[0] - math.floor(v[0]); sy = v[1] - math.floor(v[1])
                    x = an + sx; y = bn + sy; r2 = x*x + x*y + y*y
                    q = r2[r2 <= P*P] + z*z
                    A6 += float(np.sum(q**(-3))) + (2*math.pi/(math.sqrt(3.0)/2)) * (0.25 * (P*P + z*z)**(-2))
                    A12 += float(np.sum(q**(-6))) + (2*math.pi/(math.sqrt(3.0)/2)) * (0.10 * (P*P + z*z)**(-5))
                else:
                    A6 += (math.pi / math.sqrt(3.0)) * abs(z)**(-4)
                    A12 += (2*math.pi / (5*math.sqrt(3.0))) * abs(z)**(-10)
    A6 += 9 * 2 * (math.pi/math.sqrt(3.0)) * (ZMAX**(-4) + ZMAX**(-3)/(3*cz))
    A6 /= 3.0; A12 /= 3.0
    return -A6*A6/(2*A12), (A12/A6)**(1/6), A6, A12

def rigorous_point_bound_mp(slice_name, u_frac, h_vals, P=16, Z0=2.0, ZMAX=100.0):
    from mpmath import iv
    iv.dps = 60
    sites = {"A": iv.mpf(0), "B": iv.mpf(1)/3, "C": iv.mpf(2)/3}
    X2 = sites[slice_name[0]]; C = sites[slice_name[1]]
    u0, u1 = u_frac; h0, h1, h2 = [iv.mpf(str(x)) for x in h_vals]
    steps = [(u0, u1, h0), (X2-u0, X2-u1, h1), (C-X2, C-X2, h2)]
    cz = steps[0][2] + steps[1][2] + steps[2][2]
    s3 = iv.sqrt(3); area = s3 / 2; rho = 1 / s3; pi_s3 = iv.pi / s3
    def tail2d_iv(Pval, n):
        a = iv.mpf(Pval) - 2*rho
        return (2*iv.pi/area * (a**(2-n)/(n-2) + rho*a**(1-n)/(n-1))).b
    Pself = 60; ns = int(Pself / 0.86) + 2
    s6_lo = s12_lo = iv.mpf(0)
    a_ = np.arange(-ns, ns+1)
    aa, bb = np.meshgrid(a_, a_, indexing="ij"); aa = aa.ravel(); bb = bb.ravel()
    r2_int = aa*aa + aa*bb + bb*bb
    vals, cnts = np.unique(r2_int[(r2_int > 0) & (r2_int <= Pself*Pself)], return_counts=True)
    for rv, cv in zip(vals, cnts):
        q = iv.mpf(int(rv)); s6_lo += int(cv)*(q**(-3)); s12_lo += int(cv)*(q**(-6))
    A6 = 3 * iv.mpf([s6_lo.a, (s6_lo + tail2d_iv(Pself, 6)).b])
    A12 = 3 * iv.mpf([s12_lo.a, (s12_lo + tail2d_iv(Pself, 12)).b])
    mmax = int(math.ceil((ZMAX + float(cz.b)) / float(cz.a))) + 1
    gn = np.arange(-(P+3), P+4, dtype=float)
    an, bn = np.meshgrid(gn, gn, indexing="ij"); an = an.ravel(); bn = bn.ravel()
    G0 = 4 * iv.pi / s3
    for i in range(3):
        for j in range(3):
            base = [(k <= j) - (k <= i) for k in (1, 2, 3)]
            for m in range(-mmax, mmax+1):
                if i == j and m == 0: continue
                mu = [m + b for b in base]
                vx = mu[0]*steps[0][0] + mu[1]*steps[1][0] + mu[2]*steps[2][0]
                vy = mu[0]*steps[0][1] + mu[1]*steps[1][1] + mu[2]*steps[2][1]
                vz = mu[0]*steps[0][2] + mu[1]*steps[1][2] + mu[2]*steps[2][2]
                if float(abs(vz).a) > ZMAX: continue
                if float(abs(vz).a) < Z0:
                    fx = int(math.floor(float(vx.a))); fy = int(math.floor(float(vy.a)))
                    sx = float((vx - fx).mid); sy = float((vy - fy).mid)
                    keep = ((an+sx)**2 + (an+sx)*(bn+sy) + (bn+sy)**2) <= P*P
                    l6 = l12 = iv.mpf(0)
                    for ai, bi in zip(an[keep], bn[keep]):
                        dx = vx - fx + int(ai); dy = vy - fy + int(bi)
                        iq = 1 / (dx*dx + dx*dy + dy*dy + vz*vz); iq3 = iq*iq*iq
                        l6 += iq3; l12 += iq3*iq3
                    A6 += iv.mpf([l6.a, (l6 + tail2d_iv(P, 6)).b])
                    A12 += iv.mpf([l12.a, (l12 + tail2d_iv(P, 12)).b])
                else:
                    az = abs(vz)
                    mf6 = pi_s3 * az**(-4); mf12 = (iv.mpf(2)/5) * pi_s3 * az**(-10)
                    t6 = t12 = iv.mpf(0)
                    for n in range(1, 41):
                        glo = n * G0 * s3 / 2; ghi = n * G0; x = glo * az
                        k2 = iv.sqrt(iv.pi/(2*x)) * iv.exp(-x + 4/(2*x))
                        k5 = iv.sqrt(iv.pi/(2*x)) * iv.exp(-x + 25/(2*x))
                        t6 += 6*n*iv.pi*ghi**2/(4*az**2)*k2
                        t12 += 6*n*iv.pi*ghi**5/(1920*az**5)*k5
                    f6 = (t6 / area * iv.mpf("1.000000001")).b
                    f12 = (t12 / area * iv.mpf("1.000000001")).b
                    A6 += iv.mpf([(mf6 - f6).a, (mf6 + f6).b])
                    A12 += iv.mpf([(mf12 - f12).a, (mf12 + f12).b])
    rem = 2 * (iv.mpf(ZMAX)**(-4) + iv.mpf(ZMAX)**(-3) / (3 * cz.a))
    A6 += iv.mpf([0, (9 * 2 * pi_s3 * rem * iv.mpf("1.000000001")).b])
    A6 /= 3; A12 /= 3
    E_iv = -(A6 * A6) / (2 * A12)
    return float(E_iv.a), float(E_iv.b)

xc_cases = [
    ("xc_0", "AB", (0.1, 0.25), (0.75, 0.90, 0.85), -6.228803313, -6.228846930),
    ("xc_1", "BA", (1/3, 1/3), (2.4494897427/3, 2.4494897427/3, 2.4494897427/3), -6.506056479, -6.506101565),
    ("xc_2", "BC", (-0.2, 0.4), (0.70, 1.10, 0.95), -4.619973296, -4.620031203),
    ("xc_3", "AA", (0.3, 0.05), (1.00, 0.80, 1.20), -5.964997430, -5.965127856),
]
print("Cross-check xc_0..xc_3 vs crystal.py reported values & author lb:")
for name, sl, u, h, cry_val, auth_lb in xc_cases:
    E, lam, A6, A12 = direct_A6_A12_float(sl, u, h, P=18)
    print(f"  {name} ({sl}): indep_E={E:.9f} vs crystal.py={cry_val:.9f} (diff={E-cry_val:+.2e}), auth_lb={auth_lb:.9f} (lb<=E: {auth_lb<=E})")
    assert abs(E - cry_val) < 5e-6 and auth_lb < E

h9r = math.sqrt(2/3)
for label, sl, u, h in [
    ("9R (AB)", "AB", (1/3, 1/3), (h9r, h9r, h9r)),
    ("9R (BC)", "BC", (2/3, 2/3), (h9r, h9r, h9r)),
    ("FCC (BA)", "BA", (2/3, 2/3), (h9r, h9r, h9r)),
    ("AA min", "AA", (1/3, 1/3), (0.8232, 0.8232, 0.9706)),
    ("BB min", "BB", (2/3, 2/3), (0.8233, 0.8233, 0.9706)),
    ("BA BCC", "BA", (2/3, 2/3), (0.2041, 0.2041, 0.2041)),
]:
    E, lam, A6, A12 = direct_A6_A12_float(sl, u, h, P=18)
    print(f"  {label}: indep_E={E:.9f}, lam={lam:.6f}, A6={A6:.6f}, A12={A12:.6f}")

if HAS_MP:
    from mpmath import iv; iv.dps = 60
    h9r_iv = iv.sqrt(iv.mpf(2)/3)
    lo9, hi9 = rigorous_point_bound_mp("AB", (iv.mpf(1)/3, iv.mpf(1)/3), (h9r_iv, h9r_iv, h9r_iv), P=16)
    print(f"  mpmath.iv 9R (AB, P=16): [{lo9:.10f}, {hi9:.10f}] (author control lb=-8.610843670, float=-8.610778871)")
    assert lo9 < -8.610778871 < hi9
    lof, hif = rigorous_point_bound_mp("BA", (iv.mpf(2)/3, iv.mpf(2)/3), (h9r_iv, h9r_iv, h9r_iv), P=16)
    print(f"  mpmath.iv FCC (BA, P=16): [{lof:.10f}, {hif:.10f}] (author control lb=-8.610262610, float=-8.610199503)")
    assert lof < -8.610199503 < hif

# Monotonicity check
rng_m = np.random.default_rng(7)
max_inc6 = max_inc12 = -1e9
for _ in range(30):
    sl = ["AA","AB","BA","BB","BC"][int(rng_m.integers(0,5))]
    u = (float(rng_m.uniform(-0.3, 0.3)), float(rng_m.uniform(0.0, 0.6)))
    h = [float(rng_m.uniform(0.625, 1.5)) for _ in range(3)]
    k = int(rng_m.integers(0, 3)); h2 = list(h); h2[k] += float(rng_m.uniform(0.05, 0.5))
    _, _, a6_1, a12_1 = direct_A6_A12_float(sl, u, h, P=14)
    _, _, a6_2, a12_2 = direct_A6_A12_float(sl, u, h2, P=14)
    max_inc6 = max(max_inc6, a6_2 - a6_1); max_inc12 = max(max_inc12, a12_2 - a12_1)
print(f"Monotonicity check (30 pairs): max_inc_A6={max_inc6:.3e}, max_inc_A12={max_inc12:.3e}")
assert max_inc6 <= 1e-11 and max_inc12 <= 1e-11

# 5. FLOATING-POINT MARGIN AUDIT
print("\n=== 5. FLOATING-POINT MARGIN AUDIT ===")
def E_of_lam_q(lam, sl, u, h):
    _, _, A6, A12 = direct_A6_A12_float(sl, u, h, P=12, Z0=2.0, ZMAX=40.0)
    return 0.5 * lam**(-12) * A12 - lam**(-6) * A6

for label, sl, u, h, hw_u, hw_h, hw_l in [
    ("9R center, hw=2^-10", "AB", (1/3,1/3), (h9r,h9r,h9r), 2**-10, 2**-10, 2**-10),
    ("AB corner h=0.625, hw=2^-10", "AB", (0.2, 0.3), (0.625, 0.625, 0.625), 2**-10, 2**-10, 2**-10),
    ("AA near-aligned h3=0.625, hw=2^-8", "AA", (1/3,1/3), (0.82, 0.82, 0.625), 2**-8, 2**-8, 2**-8),
    ("BA initial box h=0.78125, hw=5/32", "BA", (0.0, 0.3), (0.78125, 0.78125, 0.78125), 3/64, 5/32, 0.05),
]:
    _, lam0, _, _ = direct_A6_A12_float(sl, u, h, P=12, Z0=2.0, ZMAX=40.0)
    x0 = np.array([lam0, u[0], u[1], h[0], h[1], h[2]])
    D = np.array([hw_l, hw_u, hw_u, hw_h, hw_h, hw_h])
    eps = 1e-4; H = np.zeros((6, 6))
    f = lambda x: E_of_lam_q(x[0], sl, (x[1], x[2]), (x[3], x[4], x[5]))
    f0 = f(x0)
    for i in range(6):
        ei = np.zeros(6); ei[i] = eps
        H[i, i] = (f(x0+ei) - 2*f0 + f(x0-ei)) / (eps*eps)
        for j in range(i+1, 6):
            ej = np.zeros(6); ej[j] = eps
            H[i, j] = H[j, i] = (f(x0+ei+ej) - f(x0+ei-ej) - f(x0-ei+ej) + f(x0-ei-ej)) / (4*eps*eps)
    nHy = float(np.linalg.norm(H * D[:, None] * D[None, :], 'fro'))
    print(f"  {label}: ||H||_F={np.linalg.norm(H,'fro'):.2f}, ||Hy||_F={nHy:.4f}, est_err={3*4e-16*nHy:.3e} vs margin 8.6e-12")

x0 = np.array([0.971, 0.21, 0.37, 0.78, 0.91, 0.83]); eps = 1e-6
f_ab = lambda x: E_of_lam_q(x[0], "AB", (x[1], x[2]), (x[3], x[4], x[5]))
gl_fd = (f_ab(x0+eps*np.eye(6)[0]) - f_ab(x0-eps*np.eye(6)[0]))/(2*eps)
_, _, A6_0, A12_0 = direct_A6_A12_float("AB", (x0[1], x0[2]), (x0[3], x0[4], x0[5]), P=12, Z0=2.0, ZMAX=40.0)
gl_an = 6*x0[0]**(-7)*A6_0 - 6*x0[0]**(-13)*A12_0
print(f"  dEt/dlam check: analytic={gl_an:.10f}, fd={gl_fd:.10f}, diff={abs(gl_an-gl_fd):.3e}")
assert abs(gl_an - gl_fd) < 1e-5

# 6. RANDOM COUNTEREXAMPLE SEARCH
print("\n=== 6. RANDOM COUNTEREXAMPLE SEARCH (min h_k >= 0.625) ===")
rng_c = np.random.default_rng(2026)
for sl in ["AB", "BA", "BC"]:
    best_e = 999.0
    for _ in range(300):
        u = (float(rng_c.uniform(-1/3, 1/3)), float(rng_c.uniform(0, 2/3)))
        if not in_F_exact(u): continue
        h = [float(rng_c.uniform(0.625, 1.25)) for _ in range(3)]
        if any(all(abs((u[k]-s[k])-round(u[k]-s[k]))<=RES_U for k in range(2)) and all(RES_H[0]<=h[k]<=RES_H[1] for k in range(3)) for s in NINE_R.get(sl, [])):
            continue
        E, _, _, _ = direct_A6_A12_float(sl, u, h, P=10, Z0=2.0, ZMAX=40.0)
        best_e = min(best_e, E)
    print(f"  {sl} outside R random min E* = {best_e:.6f} (gap above T2 = {best_e - T2:+.6f})")
    assert best_e > T2

for sl in ["AA", "BB"]:
    best_e = 999.0
    for _ in range(150):
        u = (float(rng_c.uniform(-1/3, 1/3)), float(rng_c.uniform(0, 2/3)))
        if not in_F_exact(u): continue
        h = [float(rng_c.uniform(0.625, 1.25)) for _ in range(3)]
        h[int(rng_c.integers(0,3))] = float(rng_c.uniform(1.25, 3.0))
        E, _, _, _ = direct_A6_A12_float(sl, u, h, P=10, Z0=2.0, ZMAX=40.0)
        best_e = min(best_e, E)
    print(f"  {sl} max h>1.25 random min E* = {best_e:.6f} (gap above T2 = {best_e - T2:+.6f})")
    assert best_e > T2

ZMAX = 100.0; cz_lo = 3 * 0.625
rem_auth = 9 * 2 * (math.pi/math.sqrt(3)) * 2 * (ZMAX**(-4) + ZMAX**(-3)/(3*cz_lo)) / 3
m0 = int(math.ceil(ZMAX / cz_lo)); ms = np.arange(m0, 5001, dtype=float)
actual_rem = 9 * 2 * (math.pi/math.sqrt(3)) * (float(np.sum((ms * cz_lo)**(-4))) + (5000*cz_lo)**(-3)/(3*cz_lo)) / 3
print(f"\n|z|>100 remainder check (cz_lo=1.875): actual~{actual_rem:.4e} <= bound={rem_auth:.4e}")
assert actual_rem <= rem_auth

print(f"\nALL INDEPENDENT CHECKS PASSED in {time.time() - t0:.2f}s")
