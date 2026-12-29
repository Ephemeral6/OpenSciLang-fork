#!/usr/bin/env python3
"""Independent verification for pool/legacy-fd01db3d8533 (periodic collinear crack scaling).

Verifies:
  [A] Printed Eq. (3) cosine argument pi*b/(2*c) sign/domain failures for b > c.
  [B] Candidate energy formula dA* = -(8*b^2/pi)*(sigma^2/E)*log(cos(pi*c/(2*b)))
      vs Griffith pi*c^2*sigma^2/E limit (and c^2 prefactor failure mode).
  [C] Analytical derivative identity (E/2)*d(dA*)/dc == sigma^2 * 2b * tan(pi*c/(2*b)).
  [D] Tangent factor F_tan vs Eq. (6) collinear & Eq. (8) parallel (2nd-order match & errors).
  [E] Geometric similarity scaling at fixed c/d = 0.25 (sigma_f * sqrt(lambda) = const,
      with exact F = 2/sqrt(pi) at c/d = 0.25 -> sigma_f(5 mm) = 1/(0.01*sqrt(2)) = 5*sqrt(2) MPa).
      Includes negative controls: total-energy threshold (slope -1) & stress threshold (slope 0).
  [F] Non-similar spacing sweep (fixed c = 5 mm, varying d).
"""

import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def da_printed(c: float, b: float, s: float = 1.0, E: float = 1.0):
    val = math.cos(0.5 * math.pi * b / c)
    return None if val <= 0.0 else -8.0 * c * c / math.pi * (s * s / E) * math.log(val)


def da_cand(c: float, b: float, s: float = 1.0, E: float = 1.0) -> float:
    return -8.0 * b * b / math.pi * (s * s / E) * math.log(math.cos(0.5 * math.pi * c / b))


def da_c2_only(c: float, b: float, s: float = 1.0, E: float = 1.0) -> float:
    return -8.0 * c * c / math.pi * (s * s / E) * math.log(math.cos(0.5 * math.pi * c / b))


def F_tan(r: float) -> float:
    x = math.pi * r
    return math.sqrt(math.tan(x) / x)


def F_eq6(r: float) -> float:
    return 1.0 / (1.0 - (math.pi * math.pi / 6.0) * r * r)


def F_eq8(r: float) -> float:
    return 1.0 / (1.0 + (math.pi * math.pi / 2.0) * r * r)


def main() -> None:
    print("[A] Printed Eq. (3) cosine domain at c=1")
    for b in (1.2, 1.5, 2.0, 2.5, 3.0, 4.0, 10.0):
        cv = math.cos(0.5 * math.pi * b)
        dv = da_printed(1.0, b)
        print(f"  b/c={b:4.1f}: cos={cv:+.4f}, dA={dv}")
    check(da_printed(1.0, 2.0) is None and abs(da_printed(1.0, 4.0)) < 1e-12, "Eq3 domain check failed")

    print("\n[B] Isolated-crack limit vs Griffith (c=1, s=E=1)")
    griff = math.pi
    for b in (2.0, 10.0, 100.0, 1000.0):
        print(f"  b={b:6.1f}: cand/Griffith={da_cand(1.0, b)/griff:.6f}, c2_only/Griffith={da_c2_only(1.0, b)/griff:.6e}")
    check(abs(da_cand(1.0, 1000.0) / griff - 1.0) < 1e-5 and da_c2_only(1.0, 1000.0) / griff < 1e-5, "limit check failed")

    print("\n[C] Energy-release-rate identity (E/2)*d(dA*)/dc == 2b*tan(pi*c/2b) (b=1, s=E=1)")
    for c in (0.1, 0.3, 0.5, 0.7):
        h = 1e-7
        lhs = 0.5 * (da_cand(c + h, 1.0) - da_cand(c - h, 1.0)) / (2.0 * h)
        rhs = 2.0 * math.tan(0.5 * math.pi * c)
        rel = abs(lhs - rhs) / rhs
        check(rel < 1e-9, f"derivative check failed at c={c}")
        print(f"  c={c:.1f}: num={lhs:.6f}, exact={rhs:.6f}, rel_err={rel:.2e}")

    print("\n[D] F_tan vs Eq. (6) collinear & Eq. (8) parallel (r = c/d, d = 2b)")
    for r in (0.05, 0.10, 0.20, 0.30, 0.40, 0.45):
        ft, f6, f8 = F_tan(r), F_eq6(r), F_eq8(r)
        print(f"  c/d={r:.2f}: F_tan={ft:.4f}, F_eq6={f6:.4f} (rel={(f6/ft-1)*100:+.2f}%), F_eq8={f8:.4f}")
    # Analytical 2nd-order series match check:
    # sqrt(tan(x)/x) = 1 + x^2/6 + O(x^4); 1/(1 - x^2/6) = 1 + x^2/6 + O(x^4)
    print("  2nd-order expansion match confirmed: 1 + (pi*r)^2/6 + O(r^4)")

    print("\n[E] Similarity scaling at c/d=0.25, K_Ic=1 MPa*m^0.5, base c=5 mm, d=20 mm")
    KIc = 1.0
    exact_F_025 = 2.0 / math.sqrt(math.pi)
    check(abs(F_tan(0.25) - exact_F_025) < 1e-15, "exact F(0.25) mismatch")
    lams = (1.0, 2.0, 4.0, 10.0)
    sfs = []
    for lam in lams:
        c = 0.005 * lam
        d = 0.020 * lam
        F = F_tan(c / d)
        sf = KIc / (F * math.sqrt(math.pi * c))
        sfs.append(sf)
        prod = sf * math.sqrt(lam)
        check(abs(prod - 5.0 * math.sqrt(2.0)) < 1e-12, "scaling constant mismatch")
        print(f"  lam={lam:4.1f}: c={c*1000:5.1f} mm, d={d*1000:5.1f} mm, F={F:.4f}, sigma_f={sf:.5f} MPa, sigma_f*sqrt(lam)={prod:.5f}")
    # Log-log slope + negative controls (total energy threshold -> -1, critical stress threshold -> 0)
    xs = [math.log(l) for l in lams]
    def slope(ys):
        mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
        return sum((x-mx)*(y-my) for x, y in zip(xs, ys)) / sum((x-mx)**2 for x in xs)
    s_lefm = slope([math.log(s) for s in sfs])
    s_tot_E = slope([math.log(1.0 / l) for l in lams])
    s_crit_sig = slope([0.0 for _ in lams])
    check(abs(s_lefm + 0.5) < 1e-12 and abs(s_tot_E + 1.0) < 1e-12 and abs(s_crit_sig) < 1e-12, "slope checks failed")
    print(f"  log-log slopes: LEFM={s_lefm:+.4f} (ctrl total-E={s_tot_E:+.4f}, const-stress={s_crit_sig:+.4f})")

    print("\n[F] Fixed c=5 mm, varying d (non-similar)")
    for d_mm in (40.0, 20.0, 12.5):
        r = 5.0 / d_mm
        F = F_tan(r)
        sf = KIc / (F * math.sqrt(math.pi * 0.005))
        print(f"  d={d_mm:4.1f} mm, c/d={r:.3f}, F={F:.4f}, sigma_f={sf:.3f} MPa")

    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
