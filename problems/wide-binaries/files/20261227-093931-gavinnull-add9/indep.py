"""Independent check of the line-of-sight depth term in wide-binary perspective effects.

Exact vector geometry, no small-angle approximation. Units: km/s, au, pc (1 pc = 206264.806247 au).
Usage: python indep.py            (seed 4242; prints all results)
"""
import numpy as np

PC = 206264.806247          # au per pc
GM = 1.32712440018e20       # m^3 s^-2
AU = 1.495978707e11         # m
VC1 = np.sqrt(GM / AU) / 1e3  # circular speed at 1 au for 1 Msun, km/s (29.78)


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def iso(rng, n):
    return unit(rng.normal(size=(n, 3)))


def perp_unit(rng, n1):
    a = rng.normal(size=n1.shape)
    a -= (a * n1).sum(-1, keepdims=True) * n1
    return unit(a)


def sky(v, n):
    return v - (v * n).sum(-1, keepdims=True) * n


def sample_x(rng, n, beta, xmax):
    """|x| = |z|/s at fixed s for f(r) ~ r^-beta, isotropic; x = tan(t), p(t) ~ cos(t)^beta on [0, atan(xmax)]."""
    tmax = np.arctan(xmax)
    t = np.linspace(0, tmax, 200001)
    c = np.cos(t) ** beta
    cdf = np.concatenate([[0], np.cumsum(0.5 * (c[1:] + c[:-1]) * np.diff(t))])
    cdf /= cdf[-1]
    tt = np.interp(rng.random(n), cdf, t)
    return np.tan(tt) * rng.choice([-1.0, 1.0], n)


def kepler(M, ee):
    """Solve E - e sin E = M for M in [0, 2pi): bisection on [0, 2pi] (f is monotonic), then Newton polish."""
    lo, hi = np.zeros_like(M), np.full_like(M, 2 * np.pi)
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        neg = mid - ee * np.sin(mid) - M < 0
        lo = np.where(neg, mid, lo); hi = np.where(neg, hi, mid)
    E = 0.5 * (lo + hi)
    for _ in range(3):
        E = E - (E - ee * np.sin(E) - M) / (1 - ee * np.cos(E))
    res = np.abs(E - ee * np.sin(E) - M).max()
    assert res < 1e-9, res
    return E


def s_observed(n1, z, s, d):
    """Separation a common-distance analysis sees: angle between the two lines of sight times d (star 1 distance)."""
    return d * np.arctan2(s, d + z)


def fake(n1, e, s, z, d, V1, V2, dc_mode="star1"):
    """Return estimated relative sky velocity d_c (mu2 - mu1) projected on the midpoint sky plane."""
    p1 = d * n1
    p2 = d * n1 + s[:, None] * e + z[:, None] * n1
    d1 = np.linalg.norm(p1, axis=-1)
    d2 = np.linalg.norm(p2, axis=-1)
    m1, m2 = p1 / d1[:, None], p2 / d2[:, None]
    mu1 = sky(V1, m1) / d1[:, None]
    mu2 = sky(V2, m2) / d2[:, None]
    nm = unit(m1 + m2)
    if dc_mode == "star1":
        dv = d1[:, None] * (mu2 - mu1)
    elif dc_mode == "mean":
        dv = 0.5 * (d1 + d2)[:, None] * (mu2 - mu1)
    elif dc_mode == "own":
        dv = d2[:, None] * mu2 - d1[:, None] * mu1
    return sky(dv, nm), nm


def velocities(rng, n, model):
    if model == "a":
        return 40.0 * iso(rng, n)
    return 25.0 * rng.normal(size=(n, 3))


def terms(rng, n, s_au, d_pc, beta, model, dc_mode="star1", cap_pc=1.0):
    d = d_pc * PC
    s = np.full(n, s_au)
    xmax = np.sqrt((cap_pc * PC / s_au) ** 2 - 1)
    z = sample_x(rng, n, beta, xmax) * s_au
    n1 = iso(rng, n)
    e = perp_unit(rng, n1)
    V = velocities(rng, n, model)
    T, nm = fake(n1, e, s, z, d, V, V, dc_mode)
    E, _ = fake(n1, e, s, np.zeros(n), d, V, V, dc_mode)
    Zv = T - E
    Vt = np.linalg.norm(sky(V, nm), axis=-1)
    return dict(T=np.linalg.norm(T, axis=-1), E=np.linalg.norm(E, axis=-1),
                Z=np.linalg.norm(Zv, axis=-1), Z1=np.abs(z) / d * Vt, z=z, s=s)


def main():
    rng = np.random.default_rng(4242)
    N = 400000
    print("== analytic: beta=1 median |x| =", 1 / np.sqrt(3), " q90 =", 0.9 / np.sqrt(0.19))
    xs = sample_x(rng, N, 1.0, 1e6)
    print("   sampled (no cap): median %.4f q90 %.4f" % (np.median(np.abs(xs)), np.quantile(np.abs(xs), 0.9)))

    print("== controls (s=20 kau, d=100 pc)")
    d = 100 * PC
    n1 = iso(rng, 5); e = perp_unit(rng, n1); s = np.full(5, 2e4)
    T0, _ = fake(n1, e, s, np.zeros(5), d, np.zeros((5, 3)), np.zeros((5, 3)))
    print("   V=0 -> max|T| =", np.abs(T0).max())
    Vr = 40.0 * n1  # purely radial along star 1, z=0: expect |E| ~ (s/d)*40
    E0, _ = fake(n1, e, s, np.zeros(5), d, Vr, Vr)
    print("   V radial 40 km/s: |E| =", np.linalg.norm(E0, axis=-1)[:3], " expect (s/d)*40 =", 2e4 / d * 40)

    print("== first-order check Z vs (|z|/d)|V_t|, and dc modes (beta=1, model a, d=100 pc, s=20 kau)")
    for mode in ["star1", "mean", "own"]:
        r = terms(np.random.default_rng(7), 200000, 2e4, 100, 1.0, "a", mode)
        rel = np.median(np.abs(r["Z"] - r["Z1"]) / r["Z1"])
        print("   dc=%-5s median Z=%.3e  median Z1=%.3e  median|Z-Z1|/Z1=%.2e  medZ/medE=%.3f"
              % (mode, np.median(r["Z"]), np.median(r["Z1"]), rel, np.median(r["Z"]) / np.median(r["E"])))

    print("== grid: ratio of medians Z/E, q90 Z/E, d threshold where median |T| = 0.05 vc (s=20 kau, 1 Msun)")
    s_au = 2e4
    vc = VC1 / np.sqrt(s_au)
    print("   vc(20 kau, 1 Msun) = %.5f km/s; 5%% = %.5f" % (vc, 0.05 * vc))
    for beta in [1.0, 1.6]:
        for model in ["a", "g"]:
            r = terms(np.random.default_rng(11), N, s_au, 100, beta, model)
            mZ, mE, mT = np.median(r["Z"]), np.median(r["E"]), np.median(r["T"])
            q = lambda a: np.quantile(a, 0.9)
            # everything scales ~ 1/d: solve threshold by bisection with fixed seed
            lo, hi = 50.0, 1000.0
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                rr = terms(np.random.default_rng(11), N, s_au, mid, beta, model)
                if np.median(rr["T"]) > 0.05 * vc:
                    lo = mid
                else:
                    hi = mid
            dE = 100 * mE / (0.05 * vc)
            print("   beta=%.1f model=%s: medZ/medE=%.3f  q90Z/q90E=%.3f  medT/medE=%.3f  d_thr(T)=%.1f pc  d_thr(E only)=%.1f pc"
                  % (beta, model, mZ / mE, q(r["Z"]) / q(r["E"]), mT / mE, lo, dE))

    print("== cap sensitivity (beta=1, model a, d=100 pc): medZ/medE vs r cap")
    for cap in [0.2, 0.5, 1.0, 5.0]:
        r = terms(np.random.default_rng(13), N, s_au, 100, 1.0, "a", cap_pc=cap)
        print("   cap=%.1f pc: medZ/medE=%.3f q90Z/q90E=%.3f" % (cap, np.median(r["Z"]) / np.median(r["E"]),
                                                              np.quantile(r["Z"], .9) / np.quantile(r["E"], .9)))

    print("== u>1 test at d=50 pc: self-consistent Kepler orbits, M=1 Msun, a Opik in [1,100] kau, keep 18<s_obs<22 kau")
    for ecc in ["circ", "thermal"]:
        for model in ["a", "g"]:
            rng = np.random.default_rng(99)
            n = 6000000
            a = np.exp(rng.uniform(np.log(1e3), np.log(1e5), n))
            ee = np.zeros(n) if ecc == "circ" else np.sqrt(rng.random(n))
            M = rng.uniform(0, 2 * np.pi, n)
            Ecc = kepler(M, ee)
            # orbital plane coords
            xo = a * (np.cos(Ecc) - ee); yo = a * np.sqrt(1 - ee ** 2) * np.sin(Ecc)
            rr = a * (1 - ee * np.cos(Ecc))
            vfac = VC1 / np.sqrt(a) / (1 - ee * np.cos(Ecc))  # km/s, a in au
            vxo = -vfac * np.sin(Ecc); vyo = vfac * np.sqrt(1 - ee ** 2) * np.cos(Ecc)
            # random rotation: orthonormal basis (u, w) of orbital plane
            u = iso(rng, n); w = perp_unit(rng, u)
            rel = xo[:, None] * u + yo[:, None] * w
            vrel = vxo[:, None] * u + vyo[:, None] * w
            n1 = iso(rng, n)
            z = (rel * n1).sum(-1)
            sv = rel - z[:, None] * n1
            s = np.linalg.norm(sv, axis=-1)
            d = 50 * PC
            so = s_observed(n1, z, s, d)                          # select and normalise on observed separation
            k = (so > 1.8e4) & (so < 2.2e4)
            n1, z, s, so, vrel = n1[k], z[k], s[k], so[k], vrel[k]
            e = unit(sv[k])
            V = velocities(rng, k.sum(), model)
            obs, nm = fake(n1, e, s, z, d, V, V + vrel)          # what a common-distance analysis measures
            truev = sky(vrel, nm)                                 # true sky-projected relative orbital velocity
            E, _ = fake(n1, e, s, np.zeros(len(s)), d, V, V)      # equal-distance term (removable with exact RV)
            vcs = VC1 / np.sqrt(so)
            f = lambda vv: np.mean(np.linalg.norm(vv, axis=-1) / vcs > 1)
            f0, fT, fR, fE = f(truev), f(obs), f(obs - E), f(truev + E)
            red = 1 - (fR - f0) / (fT - f0)
            print("   %-7s model=%s N=%d: f0=%.4f  f(obs)=%.4f  f(obs-E)=%.4f  f(true+E)=%.4f  excess %.4f -> %.4f  (reduced by %.1f%%)"
                  % (ecc, model, k.sum(), f0, fT, fR, fE, fT - f0, fR - f0, 100 * red))


if __name__ == "__main__":
    main()
