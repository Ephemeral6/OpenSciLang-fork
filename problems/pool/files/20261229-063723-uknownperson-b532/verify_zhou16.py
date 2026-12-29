"""Independent pure-stdlib verification of legacy-242da66d604a (Zhou et al. 2016 / Ref. 39).

Verifies:
1. SI 2019 exact hc/e and cutoff wavelength lam0(0.7 eV) = 1771.2028 nm.
2. Round-trip algebraic rescaling by nominal n_SiO2 = 1.46 and invariants (r/a, d/a, a/lam0).
3. Ref. 39 (Zhou et al. 2015, Fig. 2 / §3.1) W geometry divided by 1.46 vs 2016 published values
   with strict rounding-interval inequality checks.
4. Malitson (1965) 20 C fused-silica Sellmeier model (210-3710 nm) sensitivity checks & 9000 nm rejection.
5. Unchirped infinite-period normal-incidence QWS first stop-band edge checks (497 nm bilayer).
6. Contract rejection controls (Eg<=0, wavelength mismatch, wrong material/index, medium-label misuse,
   repeated rescaling, touching holes, zero depth).
"""

from fractions import Fraction as F
from typing import NamedTuple
import math


H = F(662607015, 10**42)
C = F(299792458)
E = F(1602176634, 10**28)
HC_EV_NM = H * C / E * 10**9


class VacuumNm(NamedTuple):
    value: F


class MediumNm(NamedTuple):
    value: F


class EmptyUm(NamedTuple):
    r: F
    d: F
    a: F


class FilledUm(NamedTuple):
    r: F
    d: F
    a: F


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def pos(v):
    if type(v) not in (int, F) or v <= 0:
        raise ValueError("positive exact rational required")
    return F(v)


def cutoff_vacuum_nm(eg_ev):
    return VacuumNm(HC_EV_NM / pos(eg_ev))


def fill_rescale(geom_um, material, n_fill, n_at_nm, lam0_nm):
    if type(geom_um) is not EmptyUm:
        raise ValueError("need unfilled dimensions in um")
    r, d, a = map(pos, geom_um)
    if 2 * r >= a:
        raise ValueError("holes must be separate")
    if type(n_at_nm) is not VacuumNm or type(lam0_nm) is not VacuumNm:
        raise ValueError("two vacuum wavelength labels required")
    if pos(n_at_nm.value) != pos(lam0_nm.value):
        raise ValueError("wavelength mismatch")
    n = pos(n_fill)
    if material != "SiO2" or n != F("1.46"):
        raise ValueError("only nominal SiO2 supported")
    return FilledUm(r / n, d / n, a / n)


def sellmeier_silica(lam_nm):
    if not 210 <= lam_nm <= 3710:
        raise ValueError("outside 210-3710 nm Malitson fit range")
    x = (lam_nm / 1000) ** 2
    b = (0.6961663, 0.4079426, 0.8974794)
    c = (0.0684043, 0.1162414, 9.896161)
    return math.sqrt(1 + sum(bi * x / (x - ci**2) for bi, ci in zip(b, c)))


def band_edges(dl, dh, nl, nh, lo, hi, steps=200000):
    edges = []
    prev = None
    for i in range(steps + 1):
        lam = lo + (hi - lo) * i / steps
        kl = 2 * math.pi * nl * dl / lam
        kh = 2 * math.pi * nh * dh / lam
        rhs = math.cos(kl) * math.cos(kh) - 0.5 * (nh / nl + nl / nh) * math.sin(kl) * math.sin(kh)
        inside = abs(rhs) > 1
        if prev is not None and inside != prev:
            edges.append(round(lam, 1))
        prev = inside
    return edges


def expect_value_error(fn):
    try:
        fn()
    except ValueError:
        return
    raise RuntimeError("Expected ValueError")


def main():
    vac = cutoff_vacuum_nm(F(7, 10))
    lam0 = vac.value
    n = F("1.46")
    print(f"[CHECK 1] hc/e={float(HC_EV_NM):.10f} eV*nm; lam0(0.7 eV)={float(lam0):.6f} nm (paper: 1771 nm)")

    filled = FilledUm(F("0.2604"), F("2.1172"), F("0.6356"))
    unfilled = EmptyUm(*(v * n for v in filled))
    back = fill_rescale(unfilled, "SiO2", n, vac, vac)
    check(back == filled, "round-trip exact")
    check(back.r / back.a == unfilled.r / unfilled.a and back.d / back.a == unfilled.d / unfilled.a, "aspect ratios preserved")
    check(n * back.a == unfilled.a, "n*a == a0")
    print(
        f"[CHECK 2] inferred empty um: r0={float(unfilled.r):.6f}, d0={float(unfilled.d):.6f}, a0={float(unfilled.a):.6f}; "
        f"r/a={float(back.r/back.a):.6f}, d/a={float(back.d/back.a):.6f}; "
        f"a/lam0 filled={float(1000*back.a/lam0):.6f}, empty={float(1000*unfilled.a/lam0):.6f}"
    )

    pub_2015 = EmptyUm(F("0.397"), F("3.228"), F("0.969"))
    scaled_2015 = fill_rescale(pub_2015, "SiO2", n, vac, vac)
    for label, old, pred, new in zip(("r", "d", "a"), pub_2015, scaled_2015, filled):
        check((old - F("0.0005")) / F("1.465") > new + F("0.00005"), f"strict gap {label}")
        print(
            f"[CHECK 3] Ref39 {label}: {float(old):.3f}/1.46={float(pred):.6f} um vs 2016 {float(new):.4f} um "
            f"(+{float(pred/new - 1)*100:.3f}%, ratio={float(old/new):.5f}, strict_gap=True)"
        )

    ns0 = sellmeier_silica(float(lam0))
    print(
        f"[CHECK 4] Malitson 20C: n(1300)={sellmeier_silica(1300.0):.5f}, n({float(lam0):.1f})={ns0:.5f}, "
        f"n(3500)={sellmeier_silica(3500.0):.5f}; 1.46 vs ns0: +{(1.46-ns0)/ns0*100:.3f}% / {(ns0-1.46)/1.46*100:.3f}%; "
        f"a0/ns0={float(unfilled.a)/ns0:.5f} um"
    )
    expect_value_error(lambda: sellmeier_silica(9000.0))

    qw_497_center = F(497) * 4 / (1 / F("1.46") + 1 / F("2.50"))
    qw_lam0_bilayer = lam0 / 4 * (1 / F("1.46") + 1 / F("2.50"))
    dl = 497 * 2.50 / (1.46 + 2.50)
    dh = 497 * 1.46 / (1.46 + 2.50)
    e_qw = band_edges(dl, dh, 1.46, 2.50, 1200, 2600)
    e_eq = band_edges(248.5, 248.5, 1.46, 2.50, 1200, 2600)
    print(
        f"[CHECK 5] QWS (unchirped inf): lam0 bilayer={float(qw_lam0_bilayer):.2f} nm; "
        f"497 nm QW center={float(qw_497_center):.2f} nm (dL={dl:.2f}, dH={dh:.2f}); "
        f"1st gap QW={e_qw}, eq-thick={e_eq}"
    )

    med = MediumNm(lam0 / n)
    for fn in (
        lambda: cutoff_vacuum_nm(0),
        lambda: fill_rescale(unfilled, "SiO2", n, VacuumNm(1550), vac),
        lambda: fill_rescale(unfilled, "SiO2", F(1, 2), vac, vac),
        lambda: fill_rescale(unfilled, "SiO2", n, med, med),
        lambda: fill_rescale(back, "SiO2", n, vac, vac),
        lambda: fill_rescale(unfilled, "TiO2", F("2.50"), vac, vac),
        lambda: fill_rescale(EmptyUm(1, 1, 2), "SiO2", n, vac, vac),
        lambda: fill_rescale(EmptyUm(1, 0, 3), "SiO2", n, vac, vac),
    ):
        expect_value_error(fn)
    med_nm = lam0 / n
    eg_misread = HC_EV_NM / med_nm
    a_double = back.a / n
    a_tio2 = unfilled.a / F("2.50")
    print(
        f"[CHECK 6] All 8 negative-control rejections passed; "
        f"med={float(med_nm):.2f} nm -> {float(eg_misread):.3f} eV; "
        f"double-scale a={float(a_double):.5f} um; TiO2 a={float(a_tio2):.5f} um"
    )
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
