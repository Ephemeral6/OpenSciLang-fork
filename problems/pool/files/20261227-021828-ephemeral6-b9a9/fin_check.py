"""Independent recomputation for legacy-abc4c7e8d93e.

Source: Lee, Kim & Kim, Energies 2018, 11, 836, Eqs. (1)-(8), Tables 2-3,
Appendix B. Uses scipy Bessel functions and brentq; table3.csv is a manual
transcription of Table 3 (page 6-7 of the published PDF).
Run: python fin_check.py table3.csv
"""
import csv
import sys
from math import pi, sqrt, hypot

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq
from scipy.special import i0e, i1e

D, L, t = 0.06, 0.05, 0.001          # m, Table 2
KS = 138.0                            # W/(m K), Al 5052 fins (Sec. 2)


def eta(h, H, ks=KS):
    """Eq. (6)/(A7): eta = 2 I1(x) / (x I0(x)), x = sqrt(2 h t / ks) H / t."""
    x = sqrt(2 * h * t / ks) * H / t
    if x == 0:
        return 1.0
    return 2 * i1e(x) / (x * i0e(x))


def areas(N, H, use_pi=True, af_mode="paper"):
    Ab = (pi if use_pi else 1.0) * L * D - t * L * N            # Eq. (4)
    if af_mode == "paper":
        Af = t * H + L * H + hypot(L, H) * t                     # Eq. (5)
    elif af_mode == "one_face":
        Af = L * H / 2
    return Ab, Af


def solve_h(G, N, H, ks=KS, **kw):
    Ab, Af = areas(N, H, **kw)
    f = lambda h: h * (Ab + eta(h, H, ks) * N * Af) - G
    lo, hi = G / (Ab + N * Af), G / Ab
    h = brentq(f, lo * (1 - 1e-12), hi * (1 + 1e-12), xtol=1e-15, rtol=1e-15)
    return h, Ab + eta(h, H, ks) * N * Af, eta(h, H, ks)


def load(path):
    with open(path, newline="") as fh:
        return [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]


def main(path):
    rows = load(path)
    assert len(rows) == 75
    print("== positive control 1: R = dT/q for all 75 rows (printed 2-3 sig. figs)")
    worst = max(abs(r["dT"] / r["q"] - r["R"]) / r["R"] for r in rows)
    # R printed to 0.01 K/W; dT and q are rounded means, so allow the printed U_R
    bad = [(int(r["N"]), int(r["H_cm"]), r["q"], r["R"], round(r["dT"] / r["q"], 3))
           for r in rows if abs(r["dT"] / r["q"] - r["R"]) > r["UR"]]
    print(f"max rel |dT/q - R|/R = {worst:.4f}; rows with |dT/q - R| > U_R: {bad}")

    print("\n== positive control 2: eta -> 1 when ks -> inf")
    h_inf, A_inf, e_inf = solve_h(4.87 / 29.5, 18, 0.01, ks=1e12)
    Ab, Af = areas(18, 0.01)
    print(f"h(ks=1e12) = {h_inf:.6f}, G/(Ab+N Af) = {4.87/29.5/(Ab+18*Af):.6f}, eta = {e_inf:.9f}")

    print("\n== positive control 3: Appendix B eta vs direct BVP of triangular fin ODE")
    # d/dx( l(x) dth/dx ) = m^2 l(x) th, l = L (H-x)/H, th(0)=1, regular at tip
    for h, H in [(8.87, 0.01), (6.0, 0.03), (50.0, 0.03)]:
        m2 = 2 * h / (KS * t)
        eps = 1e-6 * H
        xs = np.linspace(0, H - eps, 2001)
        def fun(x, y):
            l = (H - x)
            return np.vstack([y[1], m2 * y[0] + y[1] / l])
        def bc(ya, yb):
            return np.array([ya[0] - 1, yb[1] + m2 * yb[0] * eps / 2])
        sol = solve_bvp(fun, bc, xs, np.vstack([np.ones_like(xs), np.zeros_like(xs)]), tol=1e-9, max_nodes=200000)
        q_fin = -KS * t * L * sol.sol(0)[1]            # A_c(0) = t L
        q_max = h * 2 * (L * H / 2)                    # both faces, P = 2l
        print(f"h={h}, H={H}: BVP eta = {q_fin/q_max:.6f}, Eq.(6) eta = {eta(h, H):.6f}")

    print("\n== main case: H = 1 cm, dT = 29.5 K, N = 18 vs 36 (Table 3)")
    case = {18: (4.87, 0.01, 29.5, 0.4, 20.45, 0.30), 36: (5.18, 0.03, 29.5, 0.6, 14.58, 0.32)}
    res = {}
    for N, (q, dq, T, dT, nu, dnu) in case.items():
        G = q / T
        h, A, e = solve_h(G, N, 0.01)
        h1 = G / sum(a * (N if i else 1) for i, a in enumerate(areas(N, 0.01)))
        res[N] = (G, h, A, e)
        print(f"N={N}: G={G:.5f} W/K, eta={e:.5f}, A={A:.6f} m2, h={h:.4f}, h(eta=1)={h1:.4f}, "
              f"Nu(kf=0.026)={h*D/0.026:.3f} (table {nu}+-{dnu})")
    (G1, h1, A1, _), (G2, h2, A2, _) = res[18], res[36]
    print(f"G ratio {G2/G1:.5f} (+{100*(G2/G1-1):.2f}%), h ratio {h2/h1:.5f} ({100*(h2/h1-1):.2f}%), "
          f"A ratio {A2/A1:.5f} (+{100*(A2/A1-1):.2f}%)")
    print("record: G +6.4%, h -28.8% (8.872->6.317), A +49.4% (0.018606->0.027797), eta 0.99840/0.99886")

    beta, nu_, al, g = 0.0033, 1.6e-5, 2.23e-5, 9.81
    print(f"Ra_D (record's borrowed SI properties) = {g*beta*29.5*D**3/(nu_*al):.4e}")
    # 30 C air from standard tables (Cengel): beta = 1/303.15, nu = 1.608e-5, alpha = 2.208e-5
    print(f"Ra_D (30 C table air, beta=1/T) = {g*(1/303.15)*29.5*D**3/(1.608e-5*2.208e-5):.4e}")

    print("\n== bounds: table +- as rectangular ranges")
    lo18 = (4.87 + 0.01) / (29.5 - 0.4); hi36_low = (5.18 - 0.03) / (29.5 + 0.6)
    print(f"worst corner: G36_min = {hi36_low:.5f} vs G18_max = {lo18:.5f}, still larger: {hi36_low > lo18}")
    print(f"delta to tie, worst corner = {5.15 - 4.88*30.1/29.1:.4f} W; centre = {5.18-4.87:.2f} W")
    for N, (q, dq, T, dT, *_ ) in case.items():
        hs = [solve_h((q + sq * dq) / (T + sT * dT), N, 0.01)[0] for sq in (-1, 1) for sT in (-1, 1)]
        print(f"N={N}: h range [{min(hs):.3f}, {max(hs):.3f}]")

    print("\n== all 75 rows: implied kf = h D / Nu_table")
    kfs = []
    for r in rows:
        h, A, e = solve_h(r["q"] / r["dT"], r["N"], r["H_cm"] / 100)
        kfs.append(h * D / r["Nu"])
    kfs = np.array(kfs)
    print(f"implied kf mean {kfs.mean():.5f}, sd {kfs.std(ddof=1):.5f}, CV {kfs.std(ddof=1)/kfs.mean():.4%}, "
          f"min {kfs.min():.5f}, max {kfs.max():.5f}")
    kf_hat = float(np.median(kfs))
    out = []
    for r, k in zip(rows, kfs):
        nu_pred = solve_h(r["q"] / r["dT"], r["N"], r["H_cm"] / 100)[0] * D / kf_hat
        out.append((int(r["N"]), int(r["H_cm"]), r["q"], r["Nu"], nu_pred, k))
    dev = sorted(out, key=lambda o: -abs(o[4] - o[3]) / o[3])[:6]
    print(f"with median kf {kf_hat:.5f}: largest |Nu_pred - Nu_table|/Nu_table rows:")
    for o in dev:
        print(f"  N={o[0]} H={o[1]}cm q={o[2]}: table {o[3]}, pred {o[4]:.3f} ({100*(o[4]/o[3]-1):+.2f}%), kf={o[5]:.5f}")
    within = sum(abs(o[4] - o[3]) <= 0.005 * o[3] + 0.0051 for o in out)
    print(f"rows reproduced within 0.5% + last digit: {within}/75")
    inU = sum(abs(o[4] - o[3]) <= r["UNu"] for o, r in zip(out, rows))
    print(f"rows reproduced within printed U_Nu: {inU}/75")
    for H in (1, 2, 3):
        k = np.array([o[5] for o in out if o[1] == H])
        print(f"  H={H} cm: implied kf mean {k.mean():.5f}, range [{k.min():.5f}, {k.max():.5f}]")
    print(f"kf = 0.026 inside implied range: {kfs.min() <= 0.026 <= kfs.max()}")

    print("\n== negative controls (error injection) on implied kf over 75 rows")
    for label, kw, ks in [("no pi in Eq.(4)", dict(use_pi=False), KS),
                          ("Af one face LH/2", dict(af_mode="one_face"), KS),
                          ("ks = 167", {}, 167.0)]:
        ok = [r for r in rows if areas(r["N"], r["H_cm"] / 100, **kw)[0] > 0]
        k2 = np.array([solve_h(r["q"] / r["dT"], r["N"], r["H_cm"] / 100, ks=ks, **kw)[0] * D / r["Nu"]
                       for r in ok])
        print(f"{label}: {len(rows)-len(ok)} rows with base area <= 0 skipped; on {len(ok)} rows implied kf "
              f"CV {k2.std(ddof=1)/k2.mean():.3%}, range [{k2.min():.4f}, {k2.max():.4f}]")
    hs = solve_h(5.18 / 29.5, 18, 0.01)[0], solve_h(4.87 / 29.5, 36, 0.01)[0]
    print(f"q swapped between N=18/36: G ratio {4.87/5.18:.4f} (<1, direction reverses); h {hs[0]:.3f}, {hs[1]:.3f}")
    # one-face Af on the main case
    for N in (18, 36):
        print(f"one-face Af N={N}: h={solve_h(case[N][0]/29.5, N, 0.01, af_mode='one_face')[0]:.4f}")


if __name__ == "__main__":
    main(sys.argv[1])
