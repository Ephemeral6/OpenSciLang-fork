import math
import time
from fractions import Fraction as F
import mpmath as mp

mp.mp.dps = 50


def half(s: str) -> F:
    d = len(s.split(".")[1]) if "." in s else 0
    return F(1, 2 * 10**d)


def f2m(x: F):
    return mp.mpf(x.numerator) / mp.mpf(x.denominator)


def main():
    t0 = time.perf_counter()
    print("=== A. Fistler et al. (2020) Eq.(32) & Table I ===")
    table1 = {
        "DNS": ("0.014", "7.920", "9.030", "0.024", "0.042", "70", "0.399", "1.006", "0.409"),
        "ODT": ("0.014", "7.88", "8.866", "0.024", "0.042", "68.9", "0.397", "0.660", "0.271"),
    }
    for row, (nu_s, eps_s, k_s, eta_p, tau_p, re_p, lam_p, l11_p, t11_p) in table1.items():
        nu, eps, k = F(nu_s), F(eps_s), F(k_s)
        dn, de, dk = half(nu_s), half(eps_s), half(k_s)
        tau = mp.sqrt(f2m(nu / eps))
        eta = (f2m(nu**3 / eps)) ** mp.mpf("0.25")
        lam = mp.sqrt(f2m(10 * nu * k / eps))
        re2 = 20 * k * k / (3 * nu * eps)
        re = mp.sqrt(f2m(re2))
        re_lo = mp.sqrt(f2m(20 * (k - dk) ** 2 / (3 * (nu + dn) * (eps + de))))
        re_hi = mp.sqrt(f2m(20 * (k + dk) ** 2 / (3 * (nu - dn) * (eps - de))))
        lam_lo = mp.sqrt(f2m(10 * (nu - dn) * (k - dk) / (eps + de)))
        lam_hi = mp.sqrt(f2m(10 * (nu + dn) * (k + dk) / (eps - de)))
        up = mp.sqrt(f2m(F(2, 3) * k))
        t11 = f2m(F(l11_p)) / up
        l0 = up**3 / f2m(eps)
        hl, ht = half(l11_p), half(t11_p)
        t_lo = f2m(F(l11_p) - hl) / mp.sqrt(f2m(F(2, 3) * (k + dk)))
        t_hi = f2m(F(l11_p) + hl) / mp.sqrt(f2m(F(2, 3) * (k - dk)))
        tp_v = f2m(F(t11_p))
        t_ok = bool(t_lo <= tp_v + f2m(ht) and tp_v - f2m(ht) <= t_hi)
        assert float(lam_lo) <= float(lam_p) <= float(lam_hi)
        print(f"  {row}: tau={mp.nstr(tau,5)} (pub {tau_p}) eta={mp.nstr(eta,5)} (pub {eta_p}) lam={mp.nstr(lam,5)} [{mp.nstr(lam_lo,4)},{mp.nstr(lam_hi,4)}] (pub {lam_p})")
        print(f"       Re2={re2} ({mp.nstr(f2m(re2),8)}) Re={mp.nstr(re,6)} [{mp.nstr(re_lo,5)},{mp.nstr(re_hi,5)}] (pub {re_p})")
        print(f"       u'={mp.nstr(up,6)} L11/u'={mp.nstr(t11,5)} [{mp.nstr(t_lo,5)},{mp.nstr(t_hi,5)}] pub={t11_p} ok={t_ok} | u'^3/eps={mp.nstr(l0,5)} vs L11={l11_p}")

    print("\n=== B. Integer Rattle-draft form (1e-3 SI units) ===")
    for row, (km, nm, em) in [("DNS", (9030, 14, 7920)), ("ODT", (8866, 14, 7880))]:
        num, den = 20 * km * km, 3 * nm * em
        assert num < 2**128 and den < 2**128
        print(f"  {row}: ({num}, {den}) ratio={num/den:.6f} sqrt={math.sqrt(num/den):.6f}")

    print("\n=== C. Eq.(34) particles vs Table II ===")
    nu, tau_e, rp, rf, phi = F("0.014"), F("0.042"), F(800), F(1), F("0.4")
    eta_ex = (f2m(nu**3 / F("7.920"))) ** mp.mpf("0.25")
    for st, tp_p, dpe_p, mp_p, np_p in [(1, "0.042", "0.15", "2.0e-5", 19844), (5, "0.210", "0.34", "2.2e-4", 1818)]:
        tp = st * tau_e
        dp = mp.sqrt(f2m(18 * nu * tp * rf / rp))
        mp_val = (mp.pi / 6) * f2m(rp) * dp**3
        mp_eq = 9 * mp.pi * mp.sqrt(f2m(F(2, 1) / rp) * (f2m(tp * rf * nu)) ** 3)
        assert abs(mp_val - mp_eq) < mp.mpf("1e-45")
        npd = f2m(phi * rf) / mp_val
        print(f"  St={st}: tp={float(tp)} d_p={mp.nstr(dp,7)} d_p/eta(0.024)={mp.nstr(dp/mp.mpf('0.024'),4)} d_p/eta_ex={mp.nstr(dp/eta_ex,4)} (pub {dpe_p})")
        print(f"        m_p={mp.nstr(mp_val,7)} (pub {mp_p}) n_p={mp.nstr(npd,7)} (pub {np_p}) d_p/0.014={mp.nstr(dp/mp.mpf('0.014'),4)}")
    print(f"  n_p using rounded m_p: St=1 -> {float(F('0.4')/F('2.0e-5')):.2f}, St=5 -> {float(F('0.4')/F('2.2e-4')):.2f}")

    print("\n=== D. Grid resolution interface & Martín et al. (2026) boundary ===")
    thr_exact = float(mp.pi / mp.mpf("1.5"))
    print(f"  pi/1.5 = {thr_exact:.6f}; integer 21/10 = 2.1 passes grid_resolves but exceeds pi/1.5!")
    for lbl, n, L, eta in [("Fistler N=500", 500, F(14), F("0.024")), ("Fistler min cell 0.001D", 1000, F(14), F("0.024"))]:
        h_e = float((L / n) / eta)
        km_e = float(mp.pi * n * f2m(eta / L))
        ok_21 = (int(L * 1000) * 10) <= (21 * n * int(eta * 1000))
        print(f"  {lbl}: h/eta={h_e:.4f} kmax*eta={km_e:.4f} grid_resolves(21/10)={ok_21}")
    re_l0 = 30**2 / 15
    eta_l0 = re_l0 ** (-0.75)
    km_u = math.pi * 256 / 5.5 * eta_l0
    print(f"  Martín case A: Re_L0={re_l0:.0f} eta_u/L0={eta_l0:.6f} kmax*eta_u={km_u:.4f} h/eta_u={5.5/256/eta_l0:.4f} kmax*eta_T={km_u/math.sqrt(3.5):.4f}")

    print("\n=== E. Martín et al. Table II (A–G) ===")
    t2 = {
        "A": ("505.747", "17.994", "3.90e-5", "2.57e-7"),
        "B": ("726.844", "24.190", "6.10e-5", "2.08e-7"),
        "C": ("568.300", "20.156", "4.44e-5", "2.32e-7"),
        "D": ("432.309", "17.948", "3.51e-5", "2.71e-7"),
        "E": ("770.907", "28.689", "6.82e-5", "1.85e-7"),
        "F": ("1.799", "15.557", "1.49e-5", "3.20e-5"),
        "G": ("1.799", "15.557", "1.49e-5", "3.20e-5"),
    }
    for c, (r, u, m, l0) in t2.items():
        rel = f2m(F(r) * F(u) * F(l0) / F(m))
        print(f"  {c}: Re_L0={mp.nstr(rel,5)} Re_lambda={mp.nstr(mp.sqrt(15*rel),5)}")

    print("\n=== F & H. Cross-paper Re_lambda, spectral normalization & Eq.(19)-(21) exponents ===")
    f_exp = (F(1, 4), F(5, 4))
    m_exp = (F(2, 3) + F(5, 3) * F(-1, 4), F(5, 3) * F(3, 4))
    assert f_exp == m_exp
    print(f"  Spectral exponents: Fistler={f_exp} Martin={m_exp} equal=True")
    # Eq (18) P = C_ke l^2 / T^3, Eq (19) 1/lam_ke = l^(5/3) C_ke^(1/3) / (D P^(1/3)), Eq (20) P rho D A_c / lam_ke
    # => rho l^(5/3) P^(2/3) C_ke^(1/3) A_c (printed Eq. 21 has C_ke^(4/3))
    print(f"  Eq.(19)+(20) C_ke exponent = {F(1,3)} (vs printed Eq. 21 exponent 4/3, diff = {F(4,3)-F(1,3)})")
    for row, (nu_s, eps_s, k_s, *_) in table1.items():
        nu, eps, k = F(nu_s), F(eps_s), F(k_s)
        up = mp.sqrt(f2m(F(2, 3) * k))
        lam = mp.sqrt(f2m(10 * nu * k / eps))
        l0 = up**3 / f2m(eps)
        r1 = up * lam / f2m(nu)
        r2 = mp.sqrt(15 * up * l0 / f2m(nu))
        assert abs(r1 - r2) < mp.mpf("1e-45")
        print(f"  {row}: u'lam/nu = sqrt(15 u' L0/nu) = {mp.nstr(r1,6)}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
