"""Independent verification of legacy-a3630d7191e6 (ESSD 18:7403, 2026 & Appl. Sci. 15(7):3442).

Single-threaded pure-stdlib exact-Fraction script checking:
  A. Eq. (1)/(2) usable_band across all 371 magnitude grid points M=3.50..7.20 step 0.01,
     continuity at M=4 and M=6, non-increasing monotonicity, and rejected inputs/labels
  B. Eq. (5) residual std dev vs reported Table 1 sigma values (transcribed from original record)
  C. Brune magnitude homogenisation M0 unit mixup (dyne*cm vs N*m)
  D. Peak acceleration unit conversion offset ln(980.665 cm/s^2 per g)
  E. Point-source distance ordering Rhyp = sqrt(Repi^2 + Z^2)
  F. Eq. (3) EAS quadratic mean (RMS) vs Fig. 3 caption geometric mean
  G. Literal M=5.5 finite-fault RJB threshold predicate comparison
  H. Exact piecewise coefficient verification: Eq. (2) == (5/4) * Eq. (1)
"""
from fractions import Fraction as F
import math

FLP = F("32.26")
SAFETY = F(5, 4)
M_MIN, M_MAX = F("3.5"), F("7.2")


def fhp(m):
    if m < 4:
        return F("0.15")
    if m <= 6:
        return F("-0.05") * m + F("0.35")
    return F("0.05")


def luf_eq2(m):
    if m < 4:
        return F("0.1875")
    if m <= 6:
        return F("-0.0625") * m + F("0.4375")
    return F("0.0625")


def usable_band(m, *, mag_kind="homogenised_M", unit="Hz"):
    if mag_kind != "homogenised_M" or unit != "Hz":
        raise ValueError("require homogenised_M and Hz")
    if not isinstance(m, F):
        raise TypeError("require exact Fraction")
    if not (M_MIN <= m <= M_MAX):
        raise ValueError("M outside [3.5, 7.2]")
    lo = SAFETY * fhp(m)
    hi = FLP / SAFETY
    assert lo == luf_eq2(m) and lo < hi
    return lo, hi


def main():
    print("== A. Eq.(1)/(2) usable_band on 371 exact grid points ==")
    grid = [F(k, 100) for k in range(350, 721)]
    assert len(grid) == 371
    for m in grid:
        usable_band(m)
    assert all(fhp(grid[i + 1]) <= fhp(grid[i]) for i in range(len(grid) - 1))
    assert FLP / SAFETY == F(3226, 125) == F("25.808")
    print(f"  grid={len(grid)} all satisfy LUF == (5/4)*fhp and LUF < UF={FLP/SAFETY} ({float(FLP/SAFETY)}) Hz")
    for ms in ["3.5", "4", "4.5", "5.5", "6", "7.2"]:
        m = F(ms)
        lo, hi = usable_band(m)
        print(f"  M={ms:3s}: fhp={fhp(m)} ({float(fhp(m))}) Hz | LUF={lo} ({float(lo)}) Hz | UF={hi} ({float(hi)}) Hz")
    eps = F(1, 10**12)
    for b in (F(4), F(6)):
        assert abs(fhp(b - eps) - fhp(b)) <= F(1, 20) * eps
        assert abs(fhp(b + eps) - fhp(b)) <= F(1, 20) * eps
    print("  continuity at M=4 and M=6 verified; non-increasing=True")
    for label, fn in [
        ("ML label", lambda: usable_band(F("5.5"), mag_kind="ML")),
        ("mb label", lambda: usable_band(F("5.5"), mag_kind="mb")),
        ("rad/s unit", lambda: usable_band(F("5.5"), unit="rad/s")),
        ("M=3.4", lambda: usable_band(F("3.4"))),
        ("M=8.0", lambda: usable_band(F("8.0"))),
        ("float 5.5", lambda: usable_band(5.5)),
    ]:
        try:
            fn()
            raise AssertionError(label)
        except (ValueError, TypeError) as exc:
            print(f"  [reject] {label}: {type(exc).__name__} ({exc})")

    print("== B. Eq.(5) sigma vs transcribed Table 1 ==")
    for name, tau, s2s, p0, sig in [
        ("ASK14 PGA", 0.83, 0.72, 0.72, 1.31),
        ("Arteta23 PGA", 0.65, 0.73, 0.71, 1.21),
        ("BA19 EAS5Hz", 0.81, 0.78, 0.69, 1.32),
    ]:
        s = math.sqrt(tau**2 + s2s**2 + p0**2)
        print(f"  {name:12s}: calc={s:.4f} tab={sig:.2f} |diff|={abs(s-sig):.4f}")

    print("== C. Brune M0 unit mixup (Delta_sigma = 5 MPa, beta = 3500 m/s) ==")
    for fc in (0.5, 1.0, 2.0, 5.0):
        r = 2.34 * 3500.0 / (2.0 * math.pi * fc)
        m0_nm = (16.0 / 7.0) * 5e6 * r**3
        m_dyne = (2.0 / 3.0) * math.log10(m0_nm * 1e7) - 10.7
        m_nm = (2.0 / 3.0) * math.log10(m0_nm) - 10.7
        print(f"  fc={fc:.1f} Hz: r={r:.1f} m, M0={m0_nm:.4e} N m, M(dyn cm)={m_dyne:.3f}, M(N m wrong)={m_nm:.3f}")
    print(f"  exact offset (2/3)*7 = {2.0/3.0*7.0:.4f}")

    print("== D. Acceleration unit conversion in ln space ==")
    print(f"  ln(980.665) = {math.log(980.665):.4f}")

    print("== E. Point-source Rhyp/Repi examples ==")
    for z, repi in [(5.0, 5.0), (5.0, 300.0), (20.0, 5.0), (49.0, 5.0), (49.0, 300.0)]:
        rhyp = math.hypot(repi, z)
        print(f"  Z={z:4.1f} km Repi={repi:5.1f} km Rhyp={rhyp:7.3f} km ln(Rhyp/Repi)={math.log(rhyp/repi):.4f}")

    print("== F. Eq.(3) EAS quadratic mean vs geometric mean ==")
    for h1, h2 in [(1.0, 1.0), (1.0, 4.0), (2.0, 0.5)]:
        print(f"  H1={h1:.1f} H2={h2:.1f}: RMS={math.sqrt(0.5*(h1*h1+h2*h2)):.4f}, geomean={math.sqrt(h1*h2):.4f}")

    print("== G. Literal M=5.5 RJB threshold predicate comparison ==")
    for ms in ("5.4", "5.5", "5.6"):
        m = F(ms)
        print(f"  M={ms}: ESSD(M>5.5)={m>F('5.5')}, ApplSci_S2(Mw>=5.5)={m>=F('5.5')}, ApplSci_S4(Mw>5.5)={m>F('5.5')}")

    print("== H. Exact piecewise coefficients: Eq.(2) == (5/4)*Eq.(1) ==")
    for name, c1, c2 in [
        ("M<4 const", F("0.15"), F("0.1875")),
        ("4<=M<=6 slope", F("-0.05"), F("-0.0625")),
        ("4<=M<=6 intercept", F("0.35"), F("0.4375")),
        ("M>6 const", F("0.05"), F("0.0625")),
    ]:
        assert SAFETY * c1 == c2
        print(f"  {name:18s}: (5/4)*({c1}) = {SAFETY*c1} == {c2}")


if __name__ == "__main__":
    main()
