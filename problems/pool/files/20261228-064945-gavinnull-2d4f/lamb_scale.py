"""Independent check: Lamb-wave group-velocity ratio y = cg(S0)/cg(A0) for a free,
lossless, isotropic plate under common scaling (cL, cT, h) -> s*(cL, cT, h).
Rayleigh-Lamb equations written in real form (divided by p or q so that the
expressions are real-analytic in p^2, q^2):
  S: (q^2-k^2)^2 cos(ph/2) sin(qh/2)/q + 4 k^2 p^2 [sin(ph/2)/p] cos(qh/2) = 0
  A: (q^2-k^2)^2 [sin(ph/2)/p] cos(qh/2) + 4 k^2 q^2 [sin(qh/2)/q] cos(ph/2) = 0
  p^2 = w^2/cL^2 - k^2,  q^2 = w^2/cT^2 - k^2.
Group velocity by implicit differentiation cg = -F_k / F_w.
Part 1 uses mpmath (40 digits); part 2 (fits) uses numpy/scipy in double precision.
"""
import sys
import numpy as np
import mpmath as mp
from scipy.optimize import brentq, least_squares

mp.mp.dps = 40


def cs(z2, x, lib):
    # cos(sqrt(z2) x), sin(sqrt(z2) x)/sqrt(z2), real for any sign of z2
    if z2 >= 0:
        r = lib.sqrt(z2)
        return lib.cos(r * x), (lib.sin(r * x) / r if r != 0 else x)
    r = lib.sqrt(-z2)
    return lib.cosh(r * x), lib.sinh(r * x) / r


def F(sym, w, k, cL, cT, h, lib):
    p2 = (w / cL) ** 2 - k ** 2
    q2 = (w / cT) ** 2 - k ** 2
    Cp, Sp = cs(p2, h / 2, lib)
    Cq, Sq = cs(q2, h / 2, lib)
    if sym:
        return (q2 - k ** 2) ** 2 * Cp * Sq + 4 * k ** 2 * p2 * Sp * Cq
    return (q2 - k ** 2) ** 2 * Sp * Cq + 4 * k ** 2 * q2 * Sq * Cp


def kroot_np(sym, w, cL, cT, h):
    # fundamental mode: S0 between c_R-ish and plate velocity, A0 below c_R
    f = lambda c: F(sym, w, w / c, cL, cT, h, np)
    cgrid = np.linspace(0.005 * cT, 0.999 * cL, 4000)
    vals = np.array([f(c) for c in cgrid])
    idx = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    if sym:
        cpl = 2 * cT * np.sqrt(1 - cT ** 2 / cL ** 2)
        i = idx[np.argmin(np.abs(cgrid[idx] - cpl))]
    else:
        i = idx[0]
    c = brentq(f, cgrid[i], cgrid[i + 1], xtol=1e-13, rtol=1e-15)
    return w / c


def cg_np(sym, w, cL, cT, h):
    k = kroot_np(sym, w, cL, cT, h)
    ew, ek = 1e-5 * w, 1e-5 * k
    Fw = (F(sym, w + ew, k, cL, cT, h, np) - F(sym, w - ew, k, cL, cT, h, np)) / (2 * ew)
    Fk = (F(sym, w, k + ek, cL, cT, h, np) - F(sym, w, k - ek, cL, cT, h, np)) / (2 * ek)
    return -Fk / Fw


def y_np(f, cL, cT, h):
    w = 2 * np.pi * f
    return cg_np(True, w, cL, cT, h) / cg_np(False, w, cL, cT, h)


def cg_mp(sym, w, cL, cT, h):
    w, cL, cT, h = map(mp.mpf, (w, cL, cT, h))
    k0 = kroot_np(sym, float(w), float(cL), float(cT), float(h))
    k = mp.findroot(lambda kk: F(sym, w, kk, cL, cT, h, mp), mp.mpf(k0))
    Fw = mp.diff(lambda ww: F(sym, ww, k, cL, cT, h, mp), w)
    Fk = mp.diff(lambda kk: F(sym, w, kk, cL, cT, h, mp), k)
    return -Fk / Fw, k


def y_mp(f, cL, cT, h):
    w = 2 * mp.pi * mp.mpf(f)
    gs, _ = cg_mp(True, w, cL, cT, h)
    ga, _ = cg_mp(False, w, cL, cT, h)
    return gs / ga, gs, ga


# ---- spectral collocation model, paper eqs. (10)-(15), N = 16 ----
def cheb(N):
    x = np.cos(np.pi * np.arange(N) / (N - 1))
    c = np.ones(N); c[0] = c[-1] = 2; c *= (-1) ** np.arange(N)
    X = np.tile(x, (N, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N))
    D -= np.diag(D.sum(axis=1))
    return D


def scm_w2(k, cL, cT, h, N=16):
    from scipy.linalg import eig
    D1 = cheb(N) * (2 / h); D2 = D1 @ D1; I = np.eye(N); Z = np.zeros((N, N))
    a = 0.5 * cL ** 2 / cT ** 2 - 1  # eq. (9): alpha = lambda/(2 mu)
    L = np.block([[D2 - k ** 2 * I, Z], [Z, D2 - k ** 2 * I]])
    M = np.block([[-I / cL ** 2, Z], [Z, -I / cT ** 2]])
    S = np.block([[-2 * k * D1, D2 + k ** 2 * I], [(a + 1) * D2 - a * k ** 2 * I, -k * D1]])
    for r in (0, N - 1, N, 2 * N - 1):
        L[r] = S[r]; M[r] = 0
    ev = eig(L, M, right=False)
    ev = ev[np.isfinite(ev)]
    ev = np.real(ev[(np.abs(ev.imag) < 1e-6 * np.abs(ev.real) + 1e-30) & (ev.real > 0)])
    return np.sort(ev)


if __name__ == "__main__":
    cL0, cT0, h0 = 6350.0, 3100.0, 1.0e-3        # Sensors 2021, 21, 6675, Sec. 3.1 / Table 1
    freqs = [110e3 + 10e3 * i for i in range(10)]   # 110..200 kHz (paper Sec. 3.1)
    print("== Part 1: scaling invariance, mpmath dps=40 ==")
    base = [y_mp(f, cL0, cT0, h0) for f in freqs]
    for f, (y, gs, ga) in zip(freqs, base):
        print(f"f={f/1e3:6.1f} kHz  cg_S0={float(gs):9.3f}  cg_A0={float(ga):9.3f}  y={mp.nstr(y, 15)}")
    cpl = 2 * cT0 * np.sqrt(1 - cT0 ** 2 / cL0 ** 2)
    ylow, gsl, gal = y_mp(10e3, cL0, cT0, h0)
    print(f"positive control f=10 kHz: cg_S0={float(gsl):.4f} vs plate velocity {cpl:.4f}; "
          f"cg_A0={float(gal):.3f} (should be ~2*sqrt(w)*(D/rho h)^(1/4) -> small)")
    for s in ["0.5", "0.9", "1.0005", "1.1", "3"]:
        s_ = mp.mpf(s)
        d = max(abs(y_mp(f, s_ * cL0, s_ * cT0, s_ * mp.mpf(h0))[0] / b[0] - 1) for f, b in zip(freqs, base))
        print(f"common scale s={s:7s}: max |y'/y-1| over 10 freqs = {mp.nstr(d, 3)}")
    # check cg itself scales by s
    s_ = mp.mpf("1.1")
    gs2 = y_mp(freqs[0], s_ * cL0, s_ * cT0, s_ * mp.mpf(h0))[1]
    print(f"cg_S0 ratio at s=1.1, 110 kHz: {mp.nstr(gs2 / base[0][1], 20)} (expect 1.1)")
    print("negative controls (not common scaling):")
    for lab, args in [("speeds x1.1, h fixed", (1.1 * cL0, 1.1 * cT0, h0)),
                      ("h x1.1, speeds fixed", (cL0, cT0, 1.1 * h0)),
                      ("cL x1.1 only", (1.1 * cL0, cT0, h0)),
                      ("cL,h x1.1, cT fixed", (1.1 * cL0, cT0, 1.1 * h0))]:
        d = max(abs(y_mp(f, *args)[0] / b[0] - 1) for f, b in zip(freqs, base))
        print(f"  {lab:24s}: max |y'/y-1| = {mp.nstr(d, 4)}")

    print("== Part 1b: SCM (paper eqs 10-15, N=16) vs analytic at f=150 kHz ==")
    w = 2 * np.pi * 150e3
    for sym, lab in [(True, "S0"), (False, "A0")]:
        k = kroot_np(sym, w, cL0, cT0, h0)
        for s in (1.0, 1.1):
            ev = scm_w2(k / s, s * cL0, s * cT0, s * h0)
            j = np.argmin(np.abs(ev - w ** 2))
            print(f"  {lab} s={s}: analytic k={k:.6f}/s, SCM nearest w^2 rel.err = {abs(ev[j]/w**2-1):.2e}")

    print("== Part 2: bounded noiseless fits (scipy least_squares trf) ==")
    ydat = np.array([y_np(f, cL0, cT0, h0) for f in freqs])
    lo = np.array([5000.0, 2500.0, 0.90e-3]); hi = np.array([7000.0, 3500.0, 1.10e-3])
    scale = np.array([1e3, 1e3, 1e-3])
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 20261227)
    res_fn = lambda z: np.array([y_np(f, *(z * scale)) for f in freqs]) - ydat
    for trial in range(5):
        x0 = rng.uniform(lo, hi)
        r = least_squares(res_fn, x0 / scale, bounds=(lo / scale, hi / scale), method="trf",
                          x_scale="jac", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000, diff_step=1e-6)
        cL, cT, h = r.x * scale
        print(f"  start=({x0[0]:.0f},{x0[1]:.0f},{x0[2]*1e3:.4f}mm) -> cL={cL:.2f} cT={cT:.2f} h={h*1e3:.5f}mm "
              f"sumsq={2*r.cost:.2e} nfev={r.nfev} st={r.status}  cL/h={cL/h/1e6:.6f} m/s/um  cT/h={cT/h/1e6:.6f}  cL/cT={cL/cT:.7f}")
    print(f"  truth: cL/h={cL0/h0/1e6:.6f}  cT/h={cT0/h0/1e6:.6f}  cL/cT={cL0/cT0:.7f}")
    print("== Part 3: Table 1 arithmetic ==")
    for lab, (cL, cT, h) in [("reference", (6350.00, 3100.00, 1.00)), ("solution (printed)", (6418.44, 3121.98, 1.01)),
                             ("solution, h=1.009 (from 0.90% err)", (6418.44, 3121.98, 1.009))]:
        print(f"  {lab:36s} cL/h={cL/h:.2f}  cT/h={cT/h:.2f}  cL/cT={cL/cT:.5f}")
    print(f"  dev cL/h printed: {(6418.44/1.01)/6350-1:+.4%};  with h=1.009: {(6418.44/1.009)/6350-1:+.4%}")
    print(f"  dev cT/h printed: {(3121.98/1.01)/3100-1:+.4%};  dev cL/cT: {(6418.44/3121.98)/(6350/3100)-1:+.4%}")
