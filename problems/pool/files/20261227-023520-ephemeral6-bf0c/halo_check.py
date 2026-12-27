"""Independent recheck of the 17 ESR halo formulas, arXiv:2601.05203v1 Tables 1-3 (pp. 10-11).
Requires numpy, scipy, mpmath. Run: python -I halo_check.py  (about 1-3 minutes, one process)
Formulas are my own transcription of the rendered PDF pages; p = |t0|, q = |t1|."""
import math
import numpy as np
from scipy.optimize import least_squares, minimize_scalar, brentq
import mpmath as mp

# ---- formulas: works for numpy floats and for mpmath mpf ----
def A(x):
    return abs(x)

F = {
    "1":  lambda r, a, b: 1 / (a * (r * A(b)) ** (r ** 2)),
    "2":  lambda r, a, b: 1 / (a * (-r + A(b) ** (r ** r))),
    "3":  lambda r, a, b: ((A(a) * r) ** r * A(b)) ** (-r),
    "4":  lambda r, a, b: 1 / (a * (r ** r * A(b)) ** r),
    "5":  lambda r, a, b: (1 / (r ** 2 * A(a))) ** r / b,
    "6":  lambda r, a, b: r ** 2 / (a * A(b) ** r),
    "7":  lambda r, a, b: (r ** (1 / r) * A(1 / a)) ** r / b,
    "8":  lambda r, a, b: r / (A(a) ** r * A(b)) ** r,
    "9":  lambda r, a, b: (A(a) ** r * A(b) / r) ** (-r),
    "10": lambda r, a, b: r / (a * A(b) ** r),
    "21": lambda r, a, b: 1 / r + r / (a * A(b) ** r),
    "22": lambda r, a, b: 1 / (a * (r + (b - r) / r)),
    "32": lambda r, a, b: (r ** -2 + r / a) / b,
    "38": lambda r, a, b: A(a) ** (-(A(b) ** r)),
    "49": lambda r, a, b: (r * A(a)) ** (-1 / A(b) ** r),
    "50": lambda r, a, b: (r * A(1 / a)) ** (A(b) ** (-r)),
    "53": lambda r, a, b: (r * A(1 / a)) ** (A(b) ** r),
}
RESID = {"1": 601.4, "2": 620.0, "3": 601.3, "4": 622.3, "5": 615.7, "6": 616.47, "7": 623.3,
         "8": 622.2, "9": 605.2, "10": 623.76, "21": 623.64, "22": 399.38, "32": 641.83,
         "38": 753.98, "49": 753.32, "50": 756.02, "53": 759.10}
BASE = {"1": (1.3, 0.8), "2": (0.9, 1.6), "3": (0.7, 1.4), "4": (2.0, 0.6), "5": (0.5, 1.5),
        "6": (0.3, 2.5), "7": (1.8, 0.4), "8": (1.2, 1.1), "9": (1.3, 0.9), "10": (0.4, 2.2),
        "21": (0.5, 1.7), "22": (1.1, 0.6), "32": (2.0, 1.5), "38": (0.6, 0.8), "49": (1.5, 1.3),
        "50": (2.0, 1.4), "53": (2.0, 0.7)}

NOPREF = ("3", "8", "9", "38", "49", "50", "53")
H = 0.7
LO, HI = 0.3 / H, 3.0 / H          # 0.4286 .. 4.2857 Mpc
R = np.linspace(LO, HI, 400)


def fit_family(key, target, starts=60, seed=0):
    f = F[key]
    rng = np.random.default_rng(seed)
    best = math.inf
    with np.errstate(all="ignore"):
        def res(x):
            v = f(R, x[0], x[1])
            out = (v - target) / np.abs(target)
            return np.where(np.isfinite(out), out, 1e6)
        for _ in range(starts):
            x0 = rng.choice([-1, 1], 2) * np.exp(rng.uniform(-2.5, 2.5, 2))
            try:
                s = least_squares(res, x0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
            except Exception:
                continue
            m = np.max(np.abs(res(s.x)))
            best = min(best, m)
            if best < 1e-12:
                break
    return best


def classify(err):
    return "absorbed" if err < 1e-8 else ("TIED" if err > 1e-4 else "undecided")


def unit_tests():
    print("== 1. unit absorption: max relative misfit after refitting the same formula ==")
    print(f"{'row':>4} {'identity':>10} {'len x0.7':>10} {'rho x2':>10} {'rho x0.49':>10}   length / density")
    summary = {}
    for key in F:
        f = F[key]
        rows = []
        for bi, (a, b) in enumerate([BASE[key], (BASE[key][0] * 1.37, BASE[key][1] ** 1.21)]):
            with np.errstate(all="ignore"):
                base = f(R, a, b)
                tl = f(R * H, a, b)
            assert np.all(np.isfinite(base)) and np.all(base > 0) and np.all(np.isfinite(tl)), (key, bi)
            e = [fit_family(key, base, seed=1 + bi), fit_family(key, tl, seed=2 + bi),
                 fit_family(key, 2 * base, seed=3 + bi), fit_family(key, 0.49 * base, seed=4 + bi)]
            rows.append(e)
        e = np.max(np.array(rows), axis=0)
        lab = (classify(e[1]), classify(max(e[2], e[3])))
        summary[key] = lab
        print(f"{key:>4} {e[0]:10.1e} {e[1]:10.1e} {e[2]:10.1e} {e[3]:10.1e}   {lab[0]} / {lab[1]}")
    return summary


def analytic_maps():
    """Exact parameter maps for rows that should absorb both units; lam = length factor, c = density factor."""
    lam, c = H, 2.0
    maps = {  # new (a, b) such that F(r; new) == c * F(lam r; old)
        "6": lambda a, b: (a / (c * lam ** 2), A(b) ** lam),
        "7": lambda a, b: (A(a) ** lam, b / (c * lam)),
        "10": lambda a, b: (a / (c * lam), A(b) ** lam),
        "32": lambda a, b: (a / lam ** 3, b * lam ** 2 / c),
    }
    out = {}
    for key, m in maps.items():
        a, b = BASE[key]
        na, nb = m(a, b)
        d = np.max(np.abs(F[key](R, na, nb) / (c * F[key](R * lam, a, b)) - 1))
        out[key] = d
    return out


def big(key, a, b, r):
    mp.mp.dps = 40
    try:
        return F[key](mp.mpf(r), mp.mpf(a), mp.mpf(b))
    except (ZeroDivisionError, OverflowError):
        return mp.inf


def tail_class(key, a, b):
    v = [big(key, a, b, r) for r in (50, 200, 1000)]
    v1, v3 = v[0], v[2]
    if not all(mp.isfinite(x) for x in v):
        return "grows"
    if abs(v3 - 1) < 1e-3 and abs(v[1] - 1) <= abs(v1 - 1):
        return "1"
    if v1 != 0 and abs(v3 - v1) / abs(v1) < 1e-9:
        return f"const {float(v1):.3g}"
    if abs(v3) < 1e-2 and abs(v3) <= 0.06 * abs(v1):
        return "0" + ("(-)" if v3 < 0 else "")
    if abs(v3) > 5 * abs(v1) and abs(v[1]) > abs(v1):
        return "grows" + ("(-)" if v3 < 0 else "")
    return "? " + ", ".join(mp.nstr(x, 5) for x in v)


def record_expectation(key, p, q, s):
    """The legacy record's 'Large r' column, encoded (s = sign of the prefactor parameter)."""
    neg = "(-)" if s < 0 else ""
    if key in ("1", "3", "4", "5"):
        return "0" + (neg if key != "3" else "")
    if key == "2":
        return "0" + ("(-)" if (q <= 1) != (s < 0) else "")
    if key in ("6", "10"):
        return ("0" + neg) if q > 1 else ("grows" + neg)
    if key == "7":
        return ("0" + neg) if p > 1 else ("grows" + neg)
    if key == "8":
        return "0" if (p > 1 or (p == 1 and q > 1)) else "grows"
    if key == "9":
        return "0" if p > 1 else "grows"
    if key == "21":
        return "0" if q > 1 else ("grows" + neg)
    if key == "22":
        return "0" + neg
    if key == "32":
        return "grows" + neg
    if key == "38":
        if q < 1:
            return "1"
        if p == 1:
            return "1"                     # identically 1 for p = 1
        if q == 1:
            return f"const {1/p:.3g}"
        return "0" if p > 1 else "grows"
    if key == "49":
        return "1" if q > 1 else "0"
    if key == "50":
        return "1" if q > 1 else "grows"
    if key == "53":
        return "1" if q < 1 else "grows"


def tails():
    print("\n== 2. large-r behaviour (mpmath, r = 50, 200, 1000) ==")
    n = bad = 0
    for key in F:
        cells = []
        for p in (0.5, 1.0, 2.0):
            for q in (0.5, 1.0, 2.0):
                for s in (1, -1):
                    if key in NOPREF and s < 0:
                        continue
                    if key in ("5", "7"):          # t1 is the prefactor, q plays no other role
                        a, b = p, s * q
                    else:                          # t0 signed (prefactor, or sign of the r/t0 term in 32)
                        a, b = (s * p if key not in NOPREF else p), q
                    got = tail_class(key, a, b)
                    pp, qv = (A(a), A(b))
                    exp = record_expectation(key, pp, qv, s)
                    n += 1
                    if got != exp:
                        bad += 1
                        cells.append(f"p={pp:g},q={qv:g},s={s:+d}: got {got} rec {exp}")
        print(f"row {key:>3}: {'all cells agree' if not cells else ''}")
        for c in cells:
            print("     ", c)
    print(f"cells compared {n}, mismatches {bad}")


def poles():
    print("\n== 3. poles ==")
    g = lambda r: math.exp(math.log(r) * r ** (-r))       # rank 2: pole at r needs q = g(r)
    rs = np.linspace(LO, HI, 200001)
    gv = np.exp(np.log(rs) * rs ** (-rs))
    i = int(np.argmax(gv))
    m = minimize_scalar(lambda r: -g(r), bounds=(1.0, 2.5), method="bounded", options={"xatol": 1e-12})
    print(f"rank 2: q range with a pole inside [{LO:.4f},{HI:.4f}] Mpc: [{gv.min():.6f}, {-m.fun:.6f}],"
          f" min at r={rs[int(np.argmin(gv))]:.4f}, max at r={m.x:.6f}; g(HI)={g(HI):.6f}")
    print(f"        (3/7)^((7/3)^(3/7)) = {(3/7)**((7/3)**(3/7)):.6f}")
    rr = np.linspace(1e-3, 60, 600001)
    gg = np.exp(np.log(rr) * rr ** (-rr))
    j = int(np.argmax(gg))
    print(f"        global max over 0<r<=60 (grid): {gg[j]:.6f} at r={rr[j]:.4f}; g -> 0 as r -> 0, g -> 1 as r -> inf")
    # brute check: sign change of the denominator inside the window for sample q
    for q in (0.29, 0.296, 0.5, 1.0, 1.2, 1.248, 1.25, 1.5):
        d = -rs + q ** (rs ** rs)
        print(f"        q={q:<6} denominator changes sign in window: {bool(np.any(np.sign(d[1:]) != np.sign(d[:-1])))}")
    lo22 = lambda hi: (1 - (2 * hi - 1) ** 2) / 4
    print(f"rank 22: poles r=(1±sqrt(1-4 t1))/2 inside window for {lo22(HI):.6f} <= t1 <= 0.25;"
          f" -690/49 = {-690/49:.6f}")
    for t1 in (-14.2, -14.0, 0.0, 0.25, 0.26):
        d = rs ** 2 - rs + t1
        print(f"        t1={t1:<6} r^2-r+t1 has a root in window: {bool(np.any(np.sign(d[1:]) != np.sign(d[:-1])) or np.any(d == 0) or np.min(np.abs(d)) < 1e-9)}")
    print(f"        sensitivity, window 0.3-3 instead: rank 2 q in [{g(0.3):.5f}, {-m.fun:.5f}], rank 22 t1 >= {lo22(3.0):.4f}")
    for t0 in (0.5, 2.0, 7.0):
        rr = np.linspace(0.05, 10, 400001)
        v = F["32"](rr, t0, 1.0)
        print(f"rank 32, t0={t0}: minimum at r={rr[np.argmin(v)]:.4f}, (2 t0)^(1/3)={(2*t0)**(1/3):.4f};"
              f" t0=-{t0}: sign change at r={brentq(lambda r: F['32'](r, -t0, 1.0), 0.05, 10):.6f}, |t0|^(1/3)={t0**(1/3):.6f}")
    print("rho(1e-9) for ranks 3 and 9 at (t0,t1)=(0.7,1.4),(2.5,0.3):",
          [round(float(F[k](1e-9, a, b)), 6) for k in ("3", "9") for a, b in ((0.7, 1.4), (2.5, 0.3))])
    print(f"rank 22 printed residual 399.38; next lowest among the 17 rows: {sorted(RESID.values())[1]} -> gap {sorted(RESID.values())[1]-399.38:.2f}")
    return lo22


def duplicates():
    print("\n== 4. duplicates ==")
    rng = np.random.default_rng(7)
    worst7, worst50 = 0, 0
    for _ in range(200):
        a, b = rng.uniform(0.2, 3, 2) * rng.choice([-1, 1], 2)
        worst7 = max(worst7, np.max(np.abs(F["7"](R, a, b) / F["10"](R, b, a) - 1)))
        a, b = rng.uniform(0.3, 3, 2)
        worst50 = max(worst50, np.max(np.abs(F["50"](R, a, b) / F["53"](R, a, 1 / b) - 1)))
    print(f"rank 7 (t0,t1) == rank 10 (t1,t0): max rel diff {worst7:.1e}; residuals {RESID['7']} vs {RESID['10']}")
    print(f"rank 50 (t0,t1) == rank 53 (t0,1/t1): max rel diff {worst50:.1e}; residual gap {RESID['53']-RESID['50']:.2f}")
    return worst7, worst50


def negative_controls(lo22):
    print("\n== negative controls (error injection) ==")
    lam, c = H, 2.0
    a, b = BASE["6"]
    wrong = np.max(np.abs(F["6"](R, a / (c * lam ** 2), A(b)) / (c * F["6"](R * lam, a, b)) - 1))
    print(f"rank 6 map with q'=q (wrong): max rel diff {wrong:.3f}  -> detected: {wrong > 1e-4}")
    print(f"rank 22 bound with window top 3.0: {lo22(3.0):.4f} vs {lo22(HI):.4f} -> changed: {lo22(3.0) != lo22(HI)}")
    bad50 = lambda r, a, b: (r * A(1 / a)) ** (A(b) ** (-2 * r))
    d = np.max(np.abs(bad50(R, 2.0, 1.4) / F["53"](R, 2.0, 1 / 1.4) - 1))
    print(f"rank 50 with q^(-2r): diff vs rank 53(1/q) {d:.3f} -> detected: {d > 1e-4}")
    # numeric fitter must flag a deliberately non-absorbable target: rank 6 shape times (1+0.1 r)
    tgt = F["6"](R, 0.3, 2.5) * (1 + 0.1 * R)
    e = fit_family("6", tgt, seed=11)
    print(f"rank 6 refit to target x (1+0.1 r): misfit {e:.2e} -> {classify(e)}")


if __name__ == "__main__":
    print("analytic maps (len x0.7, rho x2), max rel diff:", {k: f"{v:.1e}" for k, v in analytic_maps().items()})
    s = unit_tests()
    tied = [k for k, v in s.items() if "TIED" in v]
    both = [k for k, v in s.items() if v == ("absorbed", "absorbed")]
    print("rows tied to a unit:", len(tied), tied, "| absorb both:", both)
    tails()
    lo22 = poles()
    duplicates()
    negative_controls(lo22)
