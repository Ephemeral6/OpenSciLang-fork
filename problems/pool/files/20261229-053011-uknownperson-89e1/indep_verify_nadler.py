"""Independent verification of legacy-2c31f20ddfca (Nadler 2025 f_gal curves & Appendix C).

Portable stdlib-only script. Does NOT import or execute any author script.
Uses transcribed Fig. 1 Mcrit(z) and colossus diemer19 c_vir tables from legacy-2c31f20ddfca.
Runs identically under normal Python 3 and python -O (uses explicit check(), no assert).
"""

from math import erf, log, log10, sqrt


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


# Fig. 1 Mcrit(z) grid (z = 2.5, 3.0, ..., 40.0), log10(Mcrit/Msun)
Z = [2.5 + 0.5 * i for i in range(76)]
MCRIT = {
    "NGM23": [float(x) for x in (
        "9.04 8.98 8.91 8.83 8.73 8.31 8.02 7.97 7.91 7.86 7.80 7.73 7.65 7.55 7.42 7.25 7.11 6.96 6.86 6.78 "
        "6.69 6.61 6.57 6.54 6.50 6.46 6.42 6.39 6.36 6.33 6.30 6.27 6.23 6.20 6.19 6.17 6.15 6.13 6.11 6.11 "
        "6.11 6.11 6.11 6.11 6.12 6.12 6.12 6.12 6.13 6.13 6.13 6.14 6.14 6.15 6.15 6.16 6.16 6.17 6.17 6.18 "
        "6.18 6.19 6.19 6.20 6.21 6.21 6.21 6.21 6.22 6.22 6.22 6.23 6.23 6.23 6.23 6.24"
    ).split()],
    "BF20": [float(x) for x in (
        "9.04 8.98 8.91 8.83 8.73 8.31 8.02 7.97 7.91 7.85 7.81 7.78 7.74 7.71 7.68 7.65 7.62 7.59 7.56 7.54 "
        "7.51 7.49 7.47 7.44 7.42 7.40 7.38 7.36 7.34 7.33 7.31 7.29 7.27 7.26 7.24 7.23 7.21 7.19 7.18 7.17 "
        "7.15 7.14 7.12 7.11 7.10 7.09 7.07 7.06 7.05 7.04 7.03 7.01 7.00 6.99 6.98 6.97 6.96 6.95 6.94 6.93 "
        "6.92 6.91 6.90 6.89 6.88 6.87 6.86 6.86 6.85 6.84 6.83 6.82 6.81 6.81 6.80 6.79"
    ).split()],
}
# Diemer & Joyce (2019) median c_vir at log10(M0/Msun) = 6.5, 7.0, ..., 10.0
CVIR = {
    0: [28.462, 26.736, 25.031, 23.341, 21.661, 20.002, 18.385, 16.804],
    1: [14.701, 13.783, 12.880, 11.989, 11.107, 10.244, 9.409, 8.601],
}
APPC = {"NGM23": [(10.0, log10(2e7))], "BF20": [(10.0, log10(5e7))]}
FIG2 = {
    ("NGM23", 1): (7.04, 7.44, 7.91),
    ("NGM23", 0): (7.97, 8.86, 9.59),
    ("BF20", 1): (8.13, 8.34, 8.56),
    ("BF20", 0): (8.63, 8.98, 9.59),
}
SC1, SIG = 2.0 * 4.2, 0.16


def mu_logc(lm, zo, shift=0.0):
    if not (6.5 <= lm <= 10.0):
        raise ValueError("log10(M0/Msun) outside [6.5, 10]")
    pos = (lm - 6.5) / 0.5
    i = min(int(pos), 6)
    frac = pos - i
    return (1.0 - frac) * log10(CVIR[zo][i]) + frac * log10(CVIR[zo][i + 1]) + shift


def min_needed(lm, zo, s, pts, shift=0.0):
    c_val = 10.0 ** (mu_logc(lm, zo, shift) + s * SIG)
    k = SC1 / (c_val * (1.0 + zo) ** 2 * log(10.0))
    return min((t + k * (z - zo), z) for z, t in pts if z >= zo)


def solve_m0(zo, s, pts, shift=0.0):
    lo, hi = 6.5, 10.0
    if hi < min_needed(hi, zo, s, pts, shift)[0]:
        return None
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if mid < min_needed(mid, zo, s, pts, shift)[0]:
            lo = mid
        else:
            hi = mid
    return hi


def f_gal_appc_erf(lm, zo, zstar, mstar_log):
    # Direct evaluation of Appendix C Eq. (C2)-(C3)
    if lm <= mstar_log:
        return 0.0
    ln_ratio = (lm - mstar_log) * log(10.0)
    c_star = (SC1 / ln_ratio) * (zstar - zo) / ((1.0 + zo) ** 2)
    return 0.5 * (1.0 + erf((mu_logc(lm, zo) - log10(c_star)) / (sqrt(2.0) * SIG)))


def main():
    print("=== 1. Check Fig. 1 values at z=10 vs Appendix C M* ===")
    i10 = Z.index(10.0)
    for m in ("NGM23", "BF20"):
        m1 = MCRIT[m][i10]
        ma = APPC[m][0][1]
        print(f"  {m:5s}: Fig.1(z=10)={m1:.2f}, AppC log10(M*)={ma:.3f}, diff={ma-m1:+.3f} dex")

    print("\n=== 2. Full Eq. (1)+(2) vs Fig. 2 and Appendix C (z*=10) ===")
    max_err = 0.0
    for (name, zo), fig in FIG2.items():
        pts = list(zip(Z, MCRIT[name]))
        eq2 = [solve_m0(zo, s, pts) for s in (1, 0, -1)]
        eq2_r = tuple(round(x, 2) for x in eq2)
        zx = tuple(min_needed(m, zo, s, pts)[1] for m, s in zip(eq2, (1, 0, -1)))
        appc = [solve_m0(zo, s, APPC[name]) for s in (1, 0, -1)]
        appc_r = tuple(round(x, 2) if x is not None else None for x in appc)
        # Cross-check Eq. (C3) erf directly at appc[1]
        f_at_m50 = f_gal_appc_erf(appc[1], zo, 10.0, APPC[name][0][1])
        check(abs(f_at_m50 - 0.5) < 1e-6, f"erf cross-check {name} z0={zo}")
        # Shifted single point at median crossing
        z_med = zx[1]
        moved = [solve_m0(zo, s, [p for p in pts if p[0] == z_med]) for s in (1, 0, -1)]
        moved_r = tuple(round(x, 2) if x is not None else None for x in moved)
        errs = [abs(a - b) for a, b in zip(eq2_r, fig)]
        max_err = max(max_err, max(errs))
        m_mc = dict(pts)[z_med]
        print(f"  {name:5s} z0={zo}: Fig2={fig}  Eq2={eq2_r}  max_d={max(errs):.2f}  "
              f"AppC={appc_r} (+{appc_r[1]-fig[1]:.2f} vs Fig2)  z_cross={zx} (Mcrit={m_mc:.2f})  moved={moved_r}")
        check(round(max(errs), 6) <= 0.08, f"Eq2 vs Fig2 > 0.08 dex for {name} z0={zo}")
        check(appc[1] >= eq2[1], "AppC lower bound property")
        check(moved_r[1] == eq2_r[1], "moved M50 recovery")
        check((moved_r == eq2_r) == (len(set(zx)) == 1), "moved width equality iff single z_cross")
    print(f"  overall max |Eq2 - Fig2| = {max_err:.2f} dex (<= 0.08 dex)")

    # Check BF20 z0=1 near-tie between z=7.0 and z=7.5
    pts_bf = list(zip(Z, MCRIT["BF20"]))
    m_bf1 = solve_m0(1, 0, pts_bf)
    c_val = 10.0 ** mu_logc(m_bf1, 1)
    k = SC1 / (c_val * 4.0 * log(10.0))
    d70 = dict(pts_bf)[7.0] + k * 6.0
    d75 = dict(pts_bf)[7.5] + k * 6.5
    print(f"  BF20 z0=1 median near-tie: z=7.0 ({d70:.6f}) vs z=7.5 ({d75:.6f}), diff={d75-d70:.2e} dex")
    m16_70 = solve_m0(1, 1, [(7.0, dict(pts_bf)[7.0])])
    m16_75 = solve_m0(1, 1, [(7.5, dict(pts_bf)[7.5])])
    print(f"    moved f=0.16: z=7.0 -> {m16_70:.2f}, z=7.5 -> {m16_75:.2f}")

    print("\n=== 3. Concentration shift +/- 0.012 dex (sigma8 sensitivity) ===")
    for (name, zo) in (("NGM23", 1), ("NGM23", 0), ("BF20", 1), ("BF20", 0)):
        pts = list(zip(Z, MCRIT[name]))
        m_lo = solve_m0(zo, 0, pts, shift=+0.012)  # higher c -> lower M50
        m_hi = solve_m0(zo, 0, pts, shift=-0.012)  # lower c -> higher M50
        a_lo = solve_m0(zo, 0, APPC[name], shift=+0.012)
        a_hi = solve_m0(zo, 0, APPC[name], shift=-0.012)
        print(f"  {name:5s} z0={zo}: Eq2 M50=[{m_lo:.2f}, {m_hi:.2f}] (span={m_hi-m_lo:.2f}), "
              f"AppC-Eq2=[{a_lo-m_lo:.2f}, {a_hi-m_hi:.2f}] dex")

    # Domain negative control
    try:
        mu_logc(10.5, 0)
    except ValueError:
        print("  OK domain negative control (log10 M0=10.5 raises ValueError)")
    else:
        raise RuntimeError("expected ValueError")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
