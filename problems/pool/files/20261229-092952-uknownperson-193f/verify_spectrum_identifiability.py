"""Independent verification of spectral slope non-identifiability and LES frequency mapping.

Reference: Yalcin et al., Wind Energy Science 11, 299-319 (2026), doi:10.5194/wes-11-299-2026.
Target record: legacy-16e42f99ed8c.
"""

from fractions import Fraction
import math
import time
import numpy as np


def ols_slope(xs, ys):
    """Ordinary least-squares slope and intercept for y ~ a + b*x."""
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    resid = [y - (intercept + slope * x) for x, y in zip(xs, ys)]
    rms_resid = math.sqrt(sum(r * r for r in resid) / n)
    return slope, intercept, rms_resid


def vk_base(f, u_inf=8.0, length_scale=150.0):
    ke = 0.7468 / length_scale
    kh = 2.0 * math.pi * f / u_inf / ke
    return (1.0 + kh * kh) ** (-5.0 / 6.0)


def filt(f, fc, order):
    return 1.0 / (1.0 + (f / fc) ** order)


def toy_dist(f, fd=0.3):
    return 1.0 / (1.0 + (f / fd) ** (2.0 / 3.0))


def welch_hann_50(x, fs, nperseg=4096):
    """Minimal Hann-windowed Welch PSD estimator (50% overlap, density scaling)."""
    step = nperseg // 2
    win = np.hanning(nperseg)
    scale = fs * np.sum(win * win)
    n_seg = (len(x) - nperseg) // step + 1
    acc = np.zeros(nperseg // 2 + 1, dtype=np.float64)
    for k in range(n_seg):
        seg = x[k * step : k * step + nperseg]
        seg = seg - np.mean(seg)
        spec = np.fft.rfft(seg * win)
        acc += (spec.real * spec.real + spec.imag * spec.imag)
    psd = acc / (n_seg * scale)
    if nperseg % 2 == 0:
        psd[1:-1] *= 2.0
    else:
        psd[1:] *= 2.0
    freqs = np.fft.rfftfreq(nperseg, d=1.0 / fs)
    return freqs, psd


def main():
    t0 = time.perf_counter()

    print("=== 1. Exact bookkeeping (Sect. 3.1-3.2) ===")
    rpm = Fraction(9)
    bpf = 3 * rpm / 60
    print(f"BPF = {bpf} = {float(bpf):.4f} Hz")
    u_inf = Fraction(8)
    for dx, fc in [(Fraction(10), Fraction(1, 10)), (Fraction(5, 8), Fraction(8, 5))]:
        lam = u_inf / fc
        print(f"dx={float(dx):5.3f} m, fc={float(fc):3.1f} Hz: lambda={float(lam):5.1f} m = {float(lam/dx):.2f} cells")
    rec_t = Fraction(225) / (rpm / 60)
    print(f"225 rev at 9 rpm = {rec_t} s; samples at 80 Hz = {rec_t*80}; nominal Nyquist = {Fraction(80,2)} Hz")
    print(f"precursor dt=0.5 s Nyquist = {1/(2*Fraction(1,2))} Hz; main dt=0.125 s Nyquist = {1/(2*Fraction(1,8))} Hz")

    print("\n=== 2. Fixed-point vs emission frequency (frozen turbulence, r=0.4D) ===")
    d_rot = 126.0
    r_sec = 0.4 * d_rot
    omega = 9.0 * 2.0 * math.pi / 60.0
    v_blade = omega * r_sec
    print(f"Omega*r(0.4D) = {v_blade:.6f} m/s")
    for a in (0.0, 0.2, 1.0 / 3.0):
        u_conv = 8.0 * (1.0 - a)
        u_rel = math.hypot(v_blade, u_conv)
        ratio = u_rel / u_conv
        cells_16 = (u_conv / 1.6) / 0.625
        print(f"a={a:.4f}: U_conv={u_conv:.4f} m/s, U_rel={u_rel:.4f} m/s, ratio={ratio:.4f}, cells@1.6Hz(0.625m)={cells_16:.2f}")
        if a in (0.0, 1.0 / 3.0):
            for ff in (0.1, 1.6, 40.0):
                print(f"   f_fix={ff:5.2f} Hz -> f_e={ff*ratio:8.2f} Hz")
            for fe in (1.0, 10.0, 100.0, 200.0):
                ff_need = fe / ratio
                print(f"   f_e={fe:6.1f} Hz -> f_fix={ff_need:7.3f} Hz, lambda={u_conv/ff_need:7.3f} m")

    print("\n=== 3. Analytical local log-log slopes (L=150 m, U=8 m/s, ke=0.7468/L) ===")
    ke = 0.7468 / 150.0
    for f in (0.00634, 0.02, 0.1, 0.4, 1.6):
        kh = 2.0 * math.pi * f / 8.0 / ke
        s11 = -(5.0 / 3.0) * kh * kh / (1.0 + kh * kh)
        s22 = 16.0 * kh * kh / (3.0 + 8.0 * kh * kh) - (11.0 / 3.0) * kh * kh / (1.0 + kh * kh)
        print(f"f={f:7.5f} Hz  khat={kh:8.3f}  slope11={s11:+.5f}  slope22(Eq.15)={s22:+.5f}")

    print("\n=== 4. Exact 76-bin deterministic counterexample ===")
    df = 80.0 / 4096.0
    all_bins = [j * df for j in range(2049)]
    bins_01_16 = [f for f in all_bins if 0.1 <= f <= 1.6]
    bins_002_01 = [f for f in all_bins if 0.02 <= f <= 0.1]
    print(f"bin count [0.1, 1.6] Hz = {len(bins_01_16)} (j=6..81); [0.02, 0.1] Hz = {len(bins_002_01)}")
    assert len(bins_01_16) == 76 and len(bins_002_01) == 4

    logf = [math.log(f) for f in bins_01_16]
    log_pa = [math.log(vk_base(f) * filt(f, 0.2, 2.0) * toy_dist(f, 0.3)) for f in bins_01_16]
    slope_a, int_a, rms_a = ols_slope(logf, log_pa)
    print(f"Case A: P*F(0.2,2)*E     slope={slope_a:.11f}, rms_resid={rms_a:.6f}")

    def slope_b(n_val):
        lp = [math.log(vk_base(f) * filt(f, 0.1, n_val)) for f in bins_01_16]
        return ols_slope(logf, lp)[0]

    s_n2 = slope_b(2.0)
    s_n4 = slope_b(4.0)
    print(f"Case B endpoints: n=2 -> {s_n2:.11f}, n=4 -> {s_n4:.11f}")

    lo, hi = 2.0, 4.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if slope_b(mid) > slope_a:
            lo = mid
        else:
            hi = mid
    n_star = 0.5 * (lo + hi)
    log_pb = [math.log(vk_base(f) * filt(f, 0.1, n_star)) for f in bins_01_16]
    slope_b_star, int_b, rms_b = ols_slope(logf, log_pb)
    print(f"Case B match: n*={n_star:.11f}, slope={slope_b_star:.11f}, |dslope|={abs(slope_b_star-slope_a):.2e}, rms_resid={rms_b:.6f}")

    # Positive control: exact algebraic identity F' = F * E
    max_id_err = max(abs(math.log(vk_base(f) * filt(f, 0.2, 2.0) * toy_dist(f, 0.3)) - math.log(vk_base(f) * (filt(f, 0.2, 2.0) * toy_dist(f, 0.3)))) for f in bins_01_16)
    # Negative control: spectra differ in shape after mean-centering log P
    mean_a = sum(log_pa) / len(log_pa)
    mean_b = sum(log_pb) / len(log_pb)
    max_shape_diff = max(abs((a - mean_a) - (b - mean_b)) for a, b in zip(log_pa, log_pb))
    print(f"Positive control (F'=F*E pointwise log diff): {max_id_err:.2e}")
    print(f"Negative control (mean-centered max |log P_A - log P_B|): {max_shape_diff:.6f}")

    # Toy distortion E slope contribution: linear-spaced 76 bins vs 400 log-uniform bins
    log_e_76 = [math.log(toy_dist(f, 0.3)) for f in bins_01_16]
    s_e_76, _, _ = ols_slope(logf, log_e_76)
    f_logunif = [10 ** (math.log10(0.1) + (math.log10(1.6) - math.log10(0.1)) * i / 399.0) for i in range(400)]
    s_e_log400, _, _ = ols_slope([math.log(f) for f in f_logunif], [math.log(toy_dist(f, 0.3)) for f in f_logunif])
    print(f"E slope contribution: 76 linear bins={s_e_76:.6f}, 400 log-uniform bins={s_e_log400:.6f}")

    # Individual deterministic filter slopes on the same 76 bins
    for fc, n_val in [(0.1, 2.0), (0.2, 2.0), (0.1, 4.0)]:
        sl, _, _ = ols_slope(logf, [math.log(vk_base(f) * filt(f, fc, n_val)) for f in bins_01_16])
        print(f"Deterministic P*F({fc},{n_val:g}): slope={sl:.11f}")

    # Fixed-filter sensitivity (same F(0.2, 2) with vs without E)
    s_no_e = ols_slope(logf, [math.log(vk_base(f) * filt(f, 0.2, 2.0)) for f in bins_01_16])[0]
    print(f"Same F(0.2,2), E effect = {slope_a - s_no_e:.6f} (equals E 76-bin slope {s_e_76:.6f})")

    # Separation check of original MC values (-3.723 +/- 0.048 vs -3.550 +/- 0.046, R=40)
    se_diff = math.sqrt((0.048 ** 2 + 0.046 ** 2) / 40.0)
    z_orig = (-3.723 - (-3.550)) / se_diff
    print(f"Orig MC diff (-3.723 vs -3.550): diff=-0.173, SE={se_diff:.5f}, |diff|/SE={abs(z_orig):.2f}")

    print("\n=== 5. Independent Welch MC cross-check (R=40, seed=20261229, nperseg=4096) ===")
    fs = 80.0
    n_sig = 120000
    freqs_fft = np.fft.rfftfreq(n_sig, 1.0 / fs)
    fpos = freqs_fft.copy()
    fpos[0] = freqs_fft[1]
    kh = 2.0 * np.pi * fpos / 8.0 / ke
    base = (1.0 + kh * kh) ** (-5.0 / 6.0)
    f_01_2 = 1.0 / (1.0 + (fpos / 0.1) ** 2.0)
    f_02_2 = 1.0 / (1.0 + (fpos / 0.2) ** 2.0)
    f_01_4 = 1.0 / (1.0 + (fpos / 0.1) ** 4.0)
    e_dist = 1.0 / (1.0 + (fpos / 0.3) ** (2.0 / 3.0))
    cases = [
        ("vK only", base),
        ("vK*F(0.1,2)", base * f_01_2),
        ("vK*F(0.2,2)", base * f_02_2),
        ("vK*F(0.1,4)", base * f_01_4),
        ("vK*E", base * e_dist),
        ("vK*E*F(0.2,2)", base * e_dist * f_02_2),
    ]
    windows = [(0.02, 0.1), (0.1, 0.4), (0.4, 1.6), (0.1, 1.6)]
    rng = np.random.default_rng(20261229)
    n_rep = 40
    noise_floor = 1e-9
    for name, spec in cases:
        amp = np.sqrt(spec + noise_floor)
        amp[0] = 0.0
        res = {w: [] for w in windows}
        for _ in range(n_rep):
            ph = rng.uniform(0.0, 2.0 * np.pi, amp.size)
            g = rng.standard_normal(amp.size)
            x = np.fft.irfft(amp * g * np.exp(1j * ph), n=n_sig)
            f_w, p_w = welch_hann_50(x, fs=fs, nperseg=4096)
            for w in windows:
                m = (f_w >= w[0]) & (f_w <= w[1])
                sl = np.polyfit(np.log(f_w[m]), np.log(p_w[m]), 1)[0]
                res[w].append(sl)
        line = " | ".join(f"[{w[0]},{w[1]}]: {np.mean(res[w]):+.3f}+/-{np.std(res[w], ddof=1):.3f}" for w in windows)
        print(f"{name:14s} {line}")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
