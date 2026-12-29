"""Independent verification of Atmosphere 2022 AOD audit findings.

Source: Zbizika, Pakszys & Zielinski, Atmosphere 2022, 13(1), 101,
        doi:10.3390/atmos13010101.
Comparison: She et al., Remote Sens. 2022, 14(6), 1411,
        doi:10.3390/rs14061411.
Target record: legacy-88e7ad42f9a7.
Uses Python standard library only (decimal, fractions, math).
"""

from decimal import Decimal, getcontext
from fractions import Fraction
import math

getcontext().prec = 30


def i_deg(b_k, man, fire):
    dlat = man[0] - fire[0]
    dlon = man[1] - fire[1]
    sq = dlat * dlat + dlon * dlon
    if sq == 0:
        return None
    r_num = math.isqrt(sq.numerator)
    r_den = math.isqrt(sq.denominator)
    r = Fraction(r_num, r_den)
    return b_k / r if r * r == sq else float(b_k) / math.sqrt(float(sq))


def great_circle_km(a, b, radius_km=6371.0):
    lat1, lat2 = math.radians(float(a[0])), math.radians(float(b[0]))
    dlat = lat2 - lat1
    dlon = math.radians(float(b[1] - a[1]))
    h = math.sin(dlat / 2) ** 2 + math.cos(lat1) * math.cos(lat2) * math.sin(dlon / 2) ** 2
    return 2.0 * radius_km * math.asin(math.sqrt(max(0.0, min(1.0, h))))


def main():
    print("=== 1. Exact Decimal MAE arithmetic (Sec. 3.2, Abstract) ===")
    tr_no, va_no = Decimal("0.00401"), Decimal("0.00443")
    tr_yes, va_yes = Decimal("0.002339"), Decimal("0.002562")
    d_tr = tr_no - tr_yes
    d_va = va_no - va_yes
    print(f"train drop = {d_tr} (stated 0.001671, match={d_tr == Decimal('0.001671')})")
    print(f"val drop   = {d_va} (stated 0.001738, match={d_va == Decimal('0.001738')})")
    print(f"train rel % = {(d_tr / tr_no * 100):.6f}%")
    print(f"val rel %   = {(d_va / va_no * 100):.6f}%")
    print(f"0.001738/0.00443 = {(Decimal('0.001738') / va_no * 100):.6f}%")
    print(f"gap +BBE = {va_yes - tr_yes}; gap -BBE = {va_no - tr_no}")
    print(f"Abstract val 0.0079 / Sec3.1 val 0.00443 = {(Decimal('0.0079') / va_no):.6f}")

    print("\n=== 2. Eq. (1) degree-space metric vs great-circle distance ===")
    b_val = Fraction(330)
    man = (Fraction(78), Fraction(15))
    p = (Fraction(68), Fraction(15))
    q = (Fraction(78), Fraction(25))
    ip, iq = i_deg(b_val, man, p), i_deg(b_val, man, q)
    dp, dq = great_circle_km(man, p), great_circle_km(man, q)
    print(f"Equal degree dist: I_P={ip}, I_Q={iq} (equal={ip==iq}); gc_P={dp:.1f} km, gc_Q={dq:.1f} km, ratio={dp/dq:.3f}")
    assert ip == iq == Fraction(33)

    r_pt = (Fraction(70), Fraction(15))
    s_pt = (Fraction(78), Fraction(50))
    ir, is_ = i_deg(b_val, man, r_pt), i_deg(b_val, man, s_pt)
    dr, ds = great_circle_km(man, r_pt), great_circle_km(man, s_pt)
    print(f"Ranking flip: I_R={ir}, I_S={is_}, I_R/I_S={ir/is_}; gc_R={dr:.1f} km, gc_S={ds:.1f} km, R_farther_but_larger_I={dr>ds and ir>is_}")
    assert ir == Fraction(165, 4) and is_ == Fraction(66, 7) and ir / is_ == Fraction(35, 8) and dr > ds

    n1 = (Fraction(779, 10), Fraction(15))
    n2 = (Fraction(78), Fraction(154, 10))
    in1, in2 = i_deg(b_val, man, n1), i_deg(b_val, man, n2)
    dn1, dn2 = great_circle_km(man, n1), great_circle_km(man, n2)
    print(f"Near flip: I_n1/I_n2={in1/in2}; gc_n1={dn1:.2f} km, gc_n2={dn2:.2f} km, n1_farther_but_larger_I={dn1>dn2 and in1>in2}")
    assert in1 == 4 * in2 and dn1 > dn2

    print(f"Zero distance (same point): I={i_deg(b_val, man, man)} (undefined)")
    assert i_deg(b_val, man, man) is None
    # Positive control: great-circle inverse distance preserves ordering
    assert (1.0 / dr < 1.0 / ds) and (1.0 / dp < 1.0 / dq)
    print("Positive control (great-circle B/d_gc ordering matches physical distance): True")

    print("\n=== 3. Synthetic Angstrom wavelength mismatch (tau_500 = 0.08) ===")
    tau500 = 0.08
    alpha_crit = math.log(1.0 + 0.00401 / tau500) / math.log(500.0 / 440.0)
    print(f"Critical alpha* for |tau_440 - tau_500| = 0.00401: {alpha_crit:.8f}")
    for lam in (440, 675, 870):
        for alpha in (Fraction(1), Fraction(3, 2)):
            tau = tau500 * (lam / 500.0) ** (-float(alpha))
            diff = abs(tau - tau500)
            print(f"lam={lam} nm, alpha={str(alpha):>3s}: tau={tau:.5f}, |diff|={diff:.5f}, >0.00401={diff>0.00401}")
    # Negative control: alpha = 0.2 < alpha*
    tau_low = tau500 * (440.0 / 500.0) ** (-0.2)
    print(f"Negative control (lam=440 nm, alpha=0.2 < alpha*): |diff|={abs(tau_low - tau500):.5f} >0.00401={abs(tau_low - tau500)>0.00401}")
    assert abs(tau_low - tau500) < 0.00401

    print("\n=== 4. Table 1 vs Tables 2-3 node counts ===")
    n_non_bbe = 9 + 2
    n_bbe = 2 * 7 * 3
    print(f"Table 1 non-BBE items = {n_non_bbe} (9 MAN + 2 NCC) vs Table 2 input nodes = 13 (match={n_non_bbe==13})")
    print(f"Table 2 (13) + BBE (2*7*3={n_bbe}) = {13 + n_bbe} vs Table 3 input nodes = 55 (match={13+n_bbe==55})")

    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
