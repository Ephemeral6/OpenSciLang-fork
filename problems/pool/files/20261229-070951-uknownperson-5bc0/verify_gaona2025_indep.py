"""Independent quantitative verification of Gaona et al. (2025),
HESS 29, 3865-3888 (doi:10.5194/hess-29-3865-2025).
Pure Python 3.12 stdlib, zero external dependencies, zero bare asserts.
"""
from fractions import Fraction
import math


def check(cond, msg):
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def cov_tca(sigma_theta, betas, sigmas_eps):
    v = sigma_theta ** 2
    return [
        [betas[i] * betas[j] * v + (sigmas_eps[i] ** 2 if i == j else 0.0) for j in range(3)]
        for i in range(3)
    ]


def main():
    print("=== 1. TCA Eqs. (3)-(4) (p. 3871) ===")
    q = cov_tca(0.08, (1.0, 1.0, 0.5), (0.04, 0.05, 0.03))
    r3_exact = q[2][2] - q[0][2] * q[1][2] / q[0][1]
    r3_printed = q[2][2] - q[0][1] * q[1][2] / q[0][1]
    r3_bias = 0.03 ** 2 + 0.5 * (0.5 - 1.0) * (0.08 ** 2)
    check(abs(r3_exact - 0.0009) < 1e-15, "exact row3")
    check(abs(r3_printed - r3_bias) < 1e-15 and r3_printed < 0, "printed row3 negative")
    q_nf = cov_tca(0.08, (1.0, 0.5, 1.0), (0.04, 0.05, 0.0))
    nf_printed = q_nf[2][2] - q_nf[0][1] * q_nf[1][2] / q_nf[0][1]
    check(abs(math.sqrt(nf_printed) - 0.08 * math.sqrt(0.5)) < 1e-15, "noise-free spurious rmse")
    print(f"Row 3 radicand: exact={r3_exact:+.6f} (RMSE={math.sqrt(r3_exact):.4f}), printed={r3_printed:+.6f} (NaN); noise-free spurious RMSE={math.sqrt(nf_printed):.6f}")

    for label, sc in (("volumetric_0.08", 0.08), ("pct_sat_15", 15.0)):
        rs = (0.87, 0.77, 0.69)
        qs = cov_tca(1.0, tuple(sc * r for r in rs), tuple(sc * math.sqrt(1 - r * r) for r in rs))
        ex = math.sqrt((qs[0][1] * qs[0][2]) / (qs[0][0] * qs[1][2]))
        lit = math.sqrt((qs[0][1] * qs[0][2] / qs[0][0]) * qs[1][2])
        check(abs(ex - 0.87) < 1e-12 and abs(lit - ex * abs(qs[1][2])) < 1e-12, "eq4 precedence")
        print(f"Eq. (4) {label}: exact={ex:.4f}, literal={lit:.6f}, |Q23|={abs(qs[1][2]):.6f}x")
    rads_1neg = ((0.40 * -0.10) / 0.25, (0.40 * 0.25) / -0.10, (-0.10 * 0.25) / 0.40)
    check(all(x < 0 for x in rads_1neg), "1-neg radicands")
    q_snow = cov_tca(1.0, (0.70, 0.60, -0.50), tuple(math.sqrt(1 - r * r) for r in (0.70, 0.60, -0.50)))
    r3_unsigned = math.sqrt((q_snow[0][2] * q_snow[1][2]) / (q_snow[2][2] * q_snow[0][1]))
    w_edo_snow = r3_unsigned / (0.70 + 0.60 + r3_unsigned)
    print(f"1-neg radicands={tuple(round(x,3) for x in rads_1neg)}; snow EDO true R=-0.50 -> unsigned +{r3_unsigned:.2f}, w_EDO={w_edo_snow:.4f}")

    print("\n=== 2. Merging Eq. (5) & Weights Eq. (6) (p. 3871) ===")
    r_t2 = (0.87, 0.77, 0.69)
    w_t2 = tuple(r / sum(r_t2) for r in r_t2)
    w_eq = (1 / 3, 1 / 3, 1 / 3)
    eq5_p = lambda s, w: -w[0] * s + (w[1] * s) * (w[2] * s)
    print(f"Triplet-2 w={tuple(round(x,4) for x in w_t2)}: s=0.5 -> {eq5_p(0.5, w_t2):+.4f}, s=1.0 -> {eq5_p(1.0, w_t2):+.4f}, s=-1.0 -> {eq5_p(-1.0, w_t2):+.4f}")
    print(f"Equal     w={tuple(round(x,4) for x in w_eq)}: s=0.5 -> {eq5_p(0.5, w_eq):+.4f}, s=1.0 -> {eq5_p(1.0, w_eq):+.4f}, s=-1.0 -> {eq5_p(-1.0, w_eq):+.4f}")
    r1, r2, r3 = r_t2
    cov_lin = sum(w * r for w, r in zip(w_t2, r_t2))
    var_lin = cov_lin ** 2 + sum((w ** 2) * (1 - r ** 2) for w, r in zip(w_t2, r_t2))
    corr_lin = cov_lin / math.sqrt(var_lin)
    snrs = [r ** 2 / (1 - r ** 2) for r in r_t2]
    corr_mvl = math.sqrt(sum(snrs) / (1 + sum(snrs)))
    corr_p_anom = (-w_t2[0] * r1) / math.sqrt(w_t2[0] ** 2 + (w_t2[1] * w_t2[2]) ** 2 * (1 + (r2 * r3) ** 2))
    mu, sig = 0.5, 0.15
    a1, a23, b23 = -w_t2[0] * sig, w_t2[1] * w_t2[2] * mu * sig, w_t2[1] * w_t2[2] * sig ** 2
    c_swi = a1 * r1 + a23 * (r2 + r3)
    v_swi = c_swi ** 2 + a1 ** 2 * (1 - r1 ** 2) + a23 ** 2 * ((1 - r2 ** 2) + (1 - r3 ** 2)) + b23 ** 2 * (1 + (r2 * r3) ** 2)
    corr_p_swi = c_swi / math.sqrt(v_swi)
    print(f"Triplet-2 exact R: lin={corr_lin:+.4f}, MVL={corr_mvl:+.4f}, Eq5_anom={corr_p_anom:+.4f}, Eq5_SWI={corr_p_swi:+.4f}")
    for lbl, rs in (("2p (0.85,0.30)", (0.85, 0.30)), ("3p (0.85,0.30,0.30)", (0.85, 0.30, 0.30))):
        ws = [r / sum(rs) for r in rs]
        cl = sum(w * r for w, r in zip(ws, rs))
        vl = cl ** 2 + sum(w ** 2 * (1 - r ** 2) for w, r in zip(ws, rs))
        rl = cl / math.sqrt(vl)
        ss = sum(r ** 2 / (1 - r ** 2) for r in rs)
        ro = math.sqrt(ss / (1 + ss))
        print(f"Unequal {lbl}: best={max(rs):.4f}, Eq.(6)_lin={rl:.4f}, MVL={ro:.4f}")

    print("\n=== 3. Sect. 4.1.1 vs Fig. 3 ===")
    rows = [
        ("3a EDO-H120", Fraction(50, 100), Fraction(39, 100), Fraction(537, 1000), Fraction(415, 1000)),
        ("3b CCIp-H120", Fraction(59, 100), Fraction(48, 100), Fraction(607, 1000), Fraction(538, 1000)),
        ("3c CCIp-EDO", Fraction(55, 100), Fraction(51, 100), Fraction(591, 1000), Fraction(547, 1000)),
        ("3d EDO-H121", Fraction(59, 100), Fraction(48, 100), Fraction(570, 1000), Fraction(473, 1000)),
        ("3e CCIp-H121", Fraction(68, 100), Fraction(58, 100), Fraction(678, 1000), Fraction(599, 1000)),
    ]
    fails = 0
    for nm, tm, tn, fm, fn in rows:
        om, on = abs(tm - fm) <= Fraction(55, 10000), abs(tn - fn) <= Fraction(55, 10000)
        fails += (not om) + (not on)
        print(f"  {nm}: diff={float(tm-fm):+.3f}/{float(tn-fn):+.3f}, ok={om}/{on}")
    check(fails == 9, "expected 9/10 half-ULP fails")
    print(f"  Total half-ULP fails: {fails}/10; H120->H121 gain ratio med={float((rows[3][1]-rows[0][1])/(rows[3][3]-rows[0][3])):.2f}x, mean={float((rows[3][2]-rows[0][2])/(rows[3][4]-rows[0][4])):.2f}x")

    print("\n=== 4. Trends & MK Z>1.96 ===")
    p1 = 0.5 * math.erfc(1.96 / math.sqrt(2.0))
    p2 = math.erfc(1.96 / math.sqrt(2.0))
    lo, hi = 1.0, 2.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if 0.5 * math.erfc(mid / math.sqrt(2.0)) > 0.05:
            lo = mid
        else:
            hi = mid
    print(f"P(Z>1.96)={p1:.6f}, P(|Z|>1.96)={p2:.6f}, one-sided 0.05 z={0.5*(lo+hi):.4f}")
    # Conditional arithmetic on slopes quoted in original record (Fig. 9 not directly inspected)
    s_edo, s_h120 = -0.00073, 0.00146
    print(f"EDO s={s_edo} (conditional): 16yr(ann)={s_edo*16:+.4f}, 16yr(mo)={s_edo*192:+.4f}, 0.65*12*s={0.65*12*s_edo:+.5f}/yr")
    print(f"H120 s={s_h120} (conditional): 16yr(ann)={s_h120*16:+.4f}, 16yr(mo)={s_h120*192:+.4f}, 0.66*12*s={0.66*12*s_h120:+.5f}/yr")

    print("\n=== 5. Eq. (1) SWI ===")
    dts = (8.0, 5.0, 2.0, 0.0)
    ws = [math.exp(-d / 10.0) for d in dts]
    print(f"Const 60% SSM -> {sum(60*w for w in ws)/sum(ws):.1f}%; const 0.25 -> {sum(0.25*w for w in ws)/sum(ws):.2f}; exp(-1) tail={math.exp(-1)*100:.2f}%")
    print("ALL INDEPENDENT HESS CHECKS PASSED")


if __name__ == "__main__":
    main()
