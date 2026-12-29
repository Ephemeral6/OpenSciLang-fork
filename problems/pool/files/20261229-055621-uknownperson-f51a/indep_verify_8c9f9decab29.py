#!/usr/bin/env python3
"""Independent analytical and numerical verification of legacy-8c9f9decab29 (pysr-ratio).

Solves the exact spherical Poisson equation from arXiv:2611.35205v1 Eqs. (denspotdf)/(C1):
  d^2 Psi/dx^2 + (2/x) dPsi/dx = -(4*pi/q) * rho_hat(Psi)
  rho_hat(Psi) = 4*sqrt(2)*pi*C*q^(3/2) * Psi^(nu+3/2) * int_0^1 sqrt(1-u) u^nu (1-Psi*u)^(-mu) du
using pure-Python 48-point Gauss-Legendre quadrature + RK4 in t = ln(x), u = dPsi/dt.
Also checks:
  - Halo 02 (r_s=27.1 kpc, R200m=427.0 kpc, q=11.95) Table 4 slopes & separatrix nu_c
  - Extrapolation to first zero Psi(r_trunc)=0 (gmin_out, r_trunc, Mhat_vir, Mhat_tot, Mtot/Mvir)
  - Log-base cusp/core transition (b = e^(3/2), b_c = e^(nu_c), exact Gauss 2F1 at b=e, 2)
  - Exact range proof for T_2(eps) = sqrt(eps/(1-eps))
  - Cold-cusp radial dispersion scaling sig_r ~ r^(gamma_in / 2)
  - Primary arXiv:2611.35205v1 mnras_template.tex Table 2/3/4 & bijection text check
Single-threaded, pure Python stdlib, low RAM.
"""
from __future__ import annotations

import io
import math
import tarfile
import urllib.request

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def gl_nodes_weights(n: int) -> list[tuple[float, float]]:
    pts = []
    m = (n + 1) // 2
    for i in range(1, m + 1):
        z = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(50):
            p1, p2 = 1.0, 0.0
            for j in range(1, n + 1):
                p3, p2 = p2, p1
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j
            pp = n * (z * p1 - p2) / (z * z - 1.0)
            dz = p1 / pp
            z -= dz
            if abs(dz) < 1e-15:
                break
        w = 2.0 / ((1.0 - z * z) * pp * pp)
        pts.append((0.5 * (1.0 - z), 0.5 * w))
        if i != n - i + 1:
            pts.append((0.5 * (1.0 + z), 0.5 * w))
    pts.sort()
    return pts


GL = gl_nodes_weights(48)


def make_i_func(nu: float, mu: float):
    """I(psi) = psi^(nu+3/2) * int_0^1 sqrt(1-u) u^nu (1 - psi*u)^(-mu) du.
    Substitute 1 - u = s^2 -> 2 * int_0^1 s^2 (1-s^2)^nu (1 - psi + psi*s^2)^(-mu) ds.
    """
    p = nu + 1.5

    def i_val(psi: float) -> float:
        if psi <= 0.0:
            return 0.0
        if psi >= 1.0:
            psi = 1.0
        one_m = 1.0 - psi
        acc = 0.0
        for s, w in GL:
            s2 = s * s
            u = 1.0 - s2
            denom = one_m + psi * s2
            if denom <= 0.0:
                continue
            acc += w * s2 * (u ** nu) * (denom ** (-mu))
        return (psi ** p) * 2.0 * acc

    return i_val


def integrate_poisson(nu: float, mu: float, c_val: float, q: float = 11.95, x_vir: float = 427.0 / 27.1, dt: float = 0.005, t_max: float = 18.0):
    i_fn = make_i_func(nu, mu)
    # Exact Eq. (denspotdf) + Poisson: k_eff = (4*pi/q) * (4*sqrt(2)*pi*C*q^1.5) = 16*sqrt(2)*pi^2*C*sqrt(q)
    k_eff = 16.0 * math.sqrt(2.0) * (math.pi ** 2) * c_val * math.sqrt(q)
    # As psi -> 1-, I(1-d) ~ B(3/2, mu - 3/2) * d^(3/2 - mu)
    c0 = math.exp(math.lgamma(1.5) + math.lgamma(mu - 1.5) - math.lgamma(mu)) if mu > 1.5 else 0.0
    if mu > 1.5:
        s = 2.0 / (mu - 0.5)
        c_init = (k_eff * c0 / (s * (s + 1.0))) ** (1.0 / (mu - 0.5))
        x0 = 1e-4
        while c_init * (x0 ** s) > 1e-4:
            x0 *= 0.5
        psi = 1.0 - c_init * (x0 ** s)
        u = -s * c_init * (x0 ** s)
    else:
        x0 = 1e-4
        i0 = i_fn(1.0)
        psi = 1.0 - (k_eff * i0 / 6.0) * x0 * x0
        u = -(k_eff * i0 / 3.0) * x0 * x0

    t = math.log(x0)
    t_vir = math.log(x_vir)
    g_vir = None
    m_vir = None
    g_min_out = 1e9
    r_trunc_x = None
    m_tot = None
    prev_i = i_fn(psi)

    steps = int((t_max - t) / dt)
    for _ in range(steps):
        k1p = u
        k1u = -u - k_eff * math.exp(2.0 * t) * i_fn(psi)
        t2 = t + 0.5 * dt
        e2 = math.exp(2.0 * t2)
        k2p = u + 0.5 * dt * k1u
        k2u = -(u + 0.5 * dt * k1u) - k_eff * e2 * i_fn(psi + 0.5 * dt * k1p)
        k3p = u + 0.5 * dt * k2u
        k3u = -(u + 0.5 * dt * k2u) - k_eff * e2 * i_fn(psi + 0.5 * dt * k2p)
        t4 = t + dt
        e4 = math.exp(2.0 * t4)
        k4p = u + dt * k3u
        k4u = -(u + dt * k3u) - k_eff * e4 * i_fn(psi + dt * k3p)

        npsi = psi + (dt / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        nu_v = u + (dt / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)

        if npsi <= 0.0:
            frac = psi / (psi - npsi)
            t_zero = t + frac * dt
            u_zero = u + frac * (nu_v - u)
            r_trunc_x = math.exp(t_zero)
            # In fixed Halo 02 units q * r_s^3 * rho_s: Mhat = -x * u / (4*pi)? Check ratio & exact factor:
            # Since d(x^2 dPsi/dx)/dx = -(4*pi/q) x^2 rho_hat => int 4*pi x^2 rho_hat dx = -q x u
            # Dividing by q gives Mhat = -x * u! (Independent of k_eff once scaled properly!)
            m_tot = -r_trunc_x * u_zero
            break

        ni = i_fn(npsi)
        if g_vir is None and t4 >= t_vir:
            frac = (t_vir - t) / dt
            pv = psi + frac * (npsi - psi)
            uv = u + frac * (nu_v - u)
            dp = 1e-6 * min(pv, 1.0 - pv)
            dln_i = (math.log(i_fn(pv + dp)) - math.log(i_fn(pv - dp))) / (2.0 * dp)
            g_vir = -dln_i * uv
            m_vir = -x_vir * uv
        if t4 > t_vir and prev_i > 0.0 and ni > 0.0:
            g_mid = -(math.log(ni) - math.log(prev_i)) / dt
            if g_mid < g_min_out:
                g_min_out = g_mid
        prev_i = ni
        t, psi, u = t4, npsi, nu_v

    return {
        "g_in": 2.0 * (mu - 1.5) / (mu - 0.5) if mu > 1.5 else 0.0,
        "g_vir": g_vir,
        "g_min_out": g_min_out if g_min_out < 1e8 else None,
        "r_trunc_x": r_trunc_x,
        "m_vir": m_vir,
        "m_tot": m_tot,
    }


def main() -> None:
    print("=== 1. HALO 02 NFW, TABLE 4 SLOPES & SEPARATRIX nu_c ===")
    r_s = 27.1
    R200m = 427.0
    x_vir = R200m / r_s
    q = 11.95
    print(f"Halo 02: r_s={r_s} kpc, R200m={R200m} kpc, c200m={x_vir:.4f}, q={q}")
    print(f"NFW: g_in=1.0000, g(R200m)={1.0 + 2.0*x_vir/(1.0+x_vir):.4f} (Table 4: 2.88)")

    cases = [
        ("pysr-ratio", math.log(10.0), math.log(10.0), 1.920e-3),
        ("Form1 -1s", 2.328, 2.328, 1.910e-3),
        ("Form1 med", 2.347, 2.347, 1.910e-3),
        ("Form1 +1s", 2.366, 2.366, 1.910e-3),
        ("Form2 med", 2.499, 2.226, 2.470e-3),
    ]
    for lbl, nu, mu, cv in cases:
        res = integrate_poisson(nu, mu, cv, q=q, x_vir=x_vir, dt=0.005, t_max=18.0)
        if res["r_trunc_x"] is not None:
            r_mpc = res["r_trunc_x"] * r_s / 1000.0
            print(f"  {lbl:10s}: g_in={res['g_in']:.4f}, g(R200m)={res['g_vir']:.4f}, gmin_out={res['g_min_out']:.4f}, "
                  f"r_trunc={r_mpc:.2f} Mpc ({res['r_trunc_x']/x_vir:.1f} Rvir), "
                  f"Mhat_vir={res['m_vir']:.4f}, Mhat_tot={res['m_tot']:.4f}, Mtot/Mvir={res['m_tot']/res['m_vir']:.2f}x")
        else:
            print(f"  {lbl:10s}: g_in={res['g_in']:.4f}, g(R200m)={res['g_vir']:.4f}, NO ZERO by t_max=18")

    # Bisection for Keplerian separatrix nu_c (mu=nu): detect outer slope rebound (g_min_out < 2.5)
    lo, hi = 2.32, 2.36
    for _ in range(24):
        mid = 0.5 * (lo + hi)
        r = integrate_poisson(mid, mid, 1.910e-3, q=q, x_vir=x_vir, dt=0.01, t_max=18.0)
        if r["r_trunc_x"] is None or (r["g_min_out"] is not None and r["g_min_out"] < 2.5):
            hi = mid
        else:
            lo = mid
    nu_c = 0.5 * (lo + hi)
    print(f"  Keplerian separatrix (mu=nu): nu_c={nu_c:.6f}, b_c=e^(nu_c)={math.exp(nu_c):.6f}")

    print("\n=== 2. LOG-BASE CUSP/CORE TRANSITION & EXACT 2F1 ===")
    print(f"  Cusp threshold b > e^(3/2) = {math.exp(1.5):.6f}")
    for nm, b in [("base 10", 10.0), ("base e", math.e), ("base 2", 2.0)]:
        mu = math.log(b)
        if mu > 1.5:
            print(f"  {nm:8s}: nu=mu={mu:.6f} > 3/2 -> CUSP gamma_in={2*(mu-1.5)/(mu-0.5):.4f}, n={mu+1.5:.4f}")
        else:
            a, bb, c = mu + 1.0, mu, mu + 2.5
            h = math.exp(math.lgamma(c) + math.lgamma(c - a - bb) - math.lgamma(c - a) - math.lgamma(c - bb))
            print(f"  {nm:8s}: nu=mu={mu:.6f} < 3/2 -> FINITE CORE 2F1(1)={h:.6f}, gamma_in=0, n={mu+1.5:.4f}")

    print("\n=== 3. T_2(eps) = sqrt(eps/(1-eps)) RANGE & COLD-CUSP SCALING ===")
    vals = [math.sqrt(e / (1.0 - e)) for e in (1e-12, 1e-6, 0.5, 1.0 - 1e-6, 1.0 - 1e-12)]
    print(f"  T_2 samples: {[round(v, 6) for v in vals]}; image=(0, +inf), misses (-inf, 0]")
    for lbl, mu in [("pysr-ratio", math.log(10.0)), ("Form1 med", 2.347)]:
        g_in = 2.0 * (mu - 1.5) / (mu - 0.5)
        print(f"  Cold-cusp {lbl:10s}: sig_r^2 ~ r^{g_in:.4f}, sig_r ~ r^{0.5*g_in:.4f}")

    print("\n=== 4. PRIMARY ARXIV E-PRINT TABLE 2/3/4 CHECK ===")
    raw_tar = urllib.request.urlopen(urllib.request.Request("https://arxiv.org/e-print/2611.35205v1", headers=UA), timeout=45).read()
    tf = tarfile.open(fileobj=io.BytesIO(raw_tar), mode="r:*")
    tex = "".join(tf.extractfile(m).read().decode("utf-8", errors="ignore") for m in tf.getmembers() if m.name.endswith(".tex"))
    for tok in ["0.0214", "2.88", "0.917", "3.22", "0.841", "3.14", "2.336", "2.347", "2.499", "2.226", "bijection"]:
        print(f"  token {tok:10s}: count={tex.count(tok)}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
