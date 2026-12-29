import math
import time
from fractions import Fraction as F
import mpmath as mp
import numpy as np

mp.mp.dps = 50


def main():
    t0 = time.perf_counter()
    h = F(662607015, 10**42)
    kB = F(1380649, 10**29)
    pi50 = mp.pi
    hbar50 = mp.mpf(h.numerator) / mp.mpf(h.denominator) / (2 * pi50)
    kB50 = mp.mpf(kB.numerator) / mp.mpf(kB.denominator)

    print("=== 1. SI dimensional exponents (kg, m, s) ===")
    dim_num = (1 + 0 + 0, 0 + 0 + 2, 0 - 1 + 0)
    dim_hbar = (1, 2, -1)
    dim_res = tuple(a - b for a, b in zip(dim_num, dim_hbar))
    assert dim_res == (0, 0, 0)
    print(f"  m*Omega*<x^2>/hbar = {dim_res}")

    print("\n=== 2. Fig. 3(g) exact rational ratio sigma / (sigma/Omega_a) ===")
    sigma_hz = F(746, 10)
    rel_stab = F(986, 10**6)
    f_a = sigma_hz / rel_stab
    w_a = 2 * pi50 * mp.mpf(f_a.numerator) / mp.mpf(f_a.denominator)
    print(f"  f_a = {f_a} = {mp.nstr(mp.mpf(f_a.numerator)/mp.mpf(f_a.denominator), 15)} Hz")
    print(f"  Omega_a = 2*pi*f_a = {mp.nstr(w_a, 15)} rad/s")
    print(f"  (2*pi*sigma)/(2*pi*f_a) = {mp.nstr((2*pi50*float(sigma_hz))/w_a, 10)}")

    print("\n=== 3. Exact quantum harmonic oscillator Q = N + 1/2 ===")
    for N in [0, 1, 10, 10**10]:
        Q = F(2 * N + 1, 2)
        rel = "inf" if N == 0 else str((Q - N) / N)
        print(f"  N={N}: Q={Q}, rel_err={rel}")

    print("\n=== 4. Angular vs ordinary frequency substitution factor ===")
    m = mp.mpf("0.92e-12")
    fa_mp = mp.mpf(f_a.numerator) / mp.mpf(f_a.denominator)
    N_ref = mp.mpf("1e10")
    x2_ang = N_ref * hbar50 / (m * w_a)
    x2_hz = N_ref * hbar50 / (m * fa_mp)
    print(f"  x_rms(ang)={mp.nstr(mp.sqrt(x2_ang)*1e9, 6)} nm  x_rms(Hz)={mp.nstr(mp.sqrt(x2_hz)*1e9, 6)} nm")
    print(f"  ratio={mp.nstr(x2_hz/x2_ang, 10)} (2*pi={mp.nstr(2*pi50, 10)})")

    print("\n=== 5. Thermal baseline N_th = kB*T/(hbar*Omega) vs Bose-Einstein at T=300 K ===")
    T = mp.mpf(300)
    for f_val in [mp.mpf(10), mp.mpf(1000), fa_mp, mp.mpf(100000), mp.mpf("14e6")]:
        Nth_ang = kB50 * T / (hbar50 * 2 * pi50 * f_val)
        Nth_hz = kB50 * T / (hbar50 * f_val)
        N_be = 1 / mp.expm1(hbar50 * 2 * pi50 * f_val / (kB50 * T))
        rel_be = abs(Nth_ang - N_be) / N_be
        assert rel_be < mp.mpf("1e-5")
        print(f"  f={mp.nstr(f_val,7):>10s} Hz: N_th={mp.nstr(Nth_ang,5)}  Bose={mp.nstr(N_be,5)}  wrong_Hz={mp.nstr(Nth_hz,5)}  |diff|/Bose={mp.nstr(rel_be,3)}")

    print("\n=== 6. Comb span & tooth spacing (6000 teeth -> 5999 intervals) ===")
    iv = 6000 - 1
    assert iv * 10 == 59990
    print(f"  5999 * 10 Hz = {iv * 10} Hz; 14 MHz / 5999 = {14_000_000 / iv:.6f} Hz")
    teeth = [100_000 + n * 6_000 for n in range(-3, 4)]
    print(f"  f_n = {teeth}")

    print("\n=== 7. Integer scaling contract P = m_pg * omega * x2_pm2 & overflow/domain ===")
    cases = [
        ("positive", 920, 475381, 2411200, True),
        ("Hz-in-omega-slot", 920, 75659, 2411200, True),
        ("near-quantum", 1, 1, 1, False),
    ]
    for label, mpg, om, x2, exp_ok in cases:
        P = mpg * om * x2
        N_val = mp.mpf(P) * mp.mpf("1e-39") / hbar50
        ok = N_val >= 100
        assert ok == exp_ok
        print(f"  {label:16s}: P={P}  N={mp.nstr(N_val, 7)}  classical_ok={ok}")
    assert 10**6 * 10**9 * 10**12 == 10**27 < 2**128
    # Quantum domain guard negative control (Q < 0.5 -> reject)
    Q_small = float(mp.mpf("1e-39") / hbar50)
    assert Q_small < 0.5
    print(f"  max P = 10^27 < 2^128; P=1 gives Q={Q_small:.6e} (< 0.5, Q-0.5 would be {Q_small-0.5:.8f} < 0)")

    print("\n=== 8. Exact g^(2)(0) scale-shift identity & synthetic estimator check ===")
    # Analytic identity: g2(cN) - g2(N) = (1 - 1/c) / <N>
    rng = np.random.default_rng(777)
    fs, L, f0, k = 2.0e6, 200_000, 1.0e5, 200
    t = np.arange(L) / fs
    coh = 1.0e5 * np.cos(2.0 * np.pi * f0 * t)
    spec = np.fft.rfft(rng.standard_normal(L))
    freqs = np.fft.rfftfreq(L, 1.0 / fs)
    spec[np.abs(freqs - f0) > 100.0] = 0.0
    th = np.fft.irfft(spec, L)
    th *= 1.0e5 / th.std()
    for nm, sig in [("coherent", coh), ("thermal", th)]:
        s = (sig - sig.mean()) ** 2
        cs = np.concatenate([[0.0], np.cumsum(s)])
        Ni_k1 = (cs[k + 1 :] - cs[: -(k + 1)]) / k
        Ni_k = (cs[k:] - cs[:-k])[: len(Ni_k1)] / k
        # Same k+1 sum divided by k vs k+1 -> exact (k+1)/k
        Ni_k1_norm = (cs[k + 1 :] - cs[: -(k + 1)]) / (k + 1)
        exact_div_ratio = float(Ni_k1.mean() / Ni_k1_norm.mean())
        assert abs(exact_div_ratio - (k + 1) / k) < 1e-13
        N1 = float(Ni_k1.mean())
        g1 = float(((Ni_k1**2).mean() - N1) / (N1**2))
        c = 2.0 * math.pi
        N1c = float((c * Ni_k1).mean())
        g1c = float((((c * Ni_k1) ** 2).mean() - N1c) / (N1c**2))
        id_err = abs((g1c - g1) - (1.0 - 1.0 / c) / N1)
        assert id_err < 1e-15
        print(f"  {nm:8s}: <N>={N1:.6e}  g2={g1:.4f}  g2(2pi*N)={g1c:.4f}  div_ratio={exact_div_ratio:.6f}  id_err={id_err:.2e}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
