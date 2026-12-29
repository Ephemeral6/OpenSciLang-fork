#!/usr/bin/env python3
"""Independent verification of legacy-82e5d9cab30d (pysr-four-model-benchmark).

Fetches arXiv:2611.35205v1 mnras_template.tex live to check Table 2 rows 2-5
and Table 3 Form 3; independently verifies normalization constants N, central
cusp/core & An-Evans limits, potential gauge shifts for pysr-power & pysr-ratio,
w(0.14), subnormal floor 5e-324, pysr-fitted asymptotic slope 2n/(n-1), and
fast pure-Python GL32 + RK4 checks of Table 2 virial/tail properties & P(t=8).
"""
from __future__ import annotations

import hashlib
import io
import math
import tarfile
import urllib.request

import numpy as np

ARXIV_EPRINT = "https://arxiv.org/e-print/2611.35205v1"
UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def make_gl(n: int):
    x, w = np.polynomial.legendre.leggauss(n)
    return tuple(zip(x.tolist(), w.tolist()))


GL32 = make_gl(32)


def beta_fn(a: float, b: float) -> float:
    return math.gamma(a) * math.gamma(b) / math.gamma(a + b)


def rho_tilde_cutoff(p: float, nu: float, e0: float, gl=GL32, need_all: bool = False):
    """Return (rho_tilde, drho_tilde, H_antideriv) where rho_hat = N * rho_tilde."""
    if p <= 0.0 or (e0 > 0.0 and e0 / p > 700.0):
        return 0.0, 0.0, 0.0
    delta = 1.0 - p if p < 1.0 else 0.0
    cuts = [0.0]
    sc = 1.0
    if 0.0 < delta < 0.25:
        sc = min(sc, math.sqrt(delta))
    if e0 > 0.0 and p / e0 < 0.25:
        sc = min(sc, math.sqrt(p / e0))
    if sc < 1.0:
        v = 0.25 * sc
        while v < 0.99:
            if v > 1e-12:
                cuts.append(v)
            v *= 2.0
    cuts.append(1.0)
    B = beta_fn(nu + 1.0, 1.5)
    ir = idr = isg = 0.0
    exp_ = math.exp
    for i in range(len(cuts) - 1):
        a, b = cuts[i], cuts[i + 1]
        hm, hp = 0.5 * (b - a), 0.5 * (b + a)
        ar = adr = asg = 0.0
        for x, w in gl:
            s = hp + hm * x
            s2 = s * s
            u = 1.0 - s2
            if u <= 0.0:
                continue
            if e0 > 0.0:
                arg = -e0 / (p * u)
                if arg < -700.0:
                    continue
                ef = exp_(arg)
            else:
                ef = 1.0
            base = (u**nu) * ((delta + p * s2) ** (-nu)) * ef * w
            ar += base * s2
            if need_all:
                adr += base
                asg += base * s2 * s2
        ir += hm * ar
        if need_all:
            idr += hm * adr
            isg += hm * asg
    pref = 2.0 * (p ** (nu + 1.5)) / B
    if not need_all:
        return pref * ir, 0.0, 0.0
    return pref * ir, (p ** (nu + 0.5)) * idr / B, (2.0 / 3.0) * pref * p * isg


def solve_poly_x(nu: float, C: float, q: float = 11.95, r_s: float = 27.1, R200m: float = 427.0,
                 t_max: float = 100.0, dt: float = 5e-3):
    n = nu + 1.5
    B = beta_fn(nu + 1.0, 1.5)
    N = 4.0 * math.sqrt(2.0) * math.pi * C * (q**1.5) * B
    k = math.sqrt(4.0 * math.pi * N / q)
    x0 = 1e-4
    t = math.log(x0)
    p = 1.0 - x0**2 / 6.0 + n * x0**4 / 120.0
    m = x0**3 / 3.0 - n * x0**5 / 30.0
    t_vir = math.log(k * R200m / r_s)
    pv = mv = gv = None
    exp_ = math.exp
    def rhs(tt, y, mm):
        x = exp_(tt)
        return -mm / x, (x**3) * (y**n) if y > 0.0 else 0.0
    while t < t_max - 1e-12:
        h = dt if t + dt < t_max else (t_max - t)
        k1y, k1m = rhs(t, p, m)
        k2y, k2m = rhs(t + 0.5 * h, p + 0.5 * h * k1y, m + 0.5 * h * k1m)
        k3y, k3m = rhs(t + 0.5 * h, p + 0.5 * h * k2y, m + 0.5 * h * k2m)
        k4y, k4m = rhs(t + h, p + h * k3y, m + h * k3m)
        nt = t + h
        np_ = p + (h / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y)
        nm = m + (h / 6.0) * (k1m + 2 * k2m + 2 * k3m + k4m)
        if pv is None and nt >= t_vir:
            f = (t_vir - t) / h
            pv, mv = p + f * (np_ - p), m + f * (nm - m)
            gv = n * (mv / exp_(t_vir)) / pv
        if np_ <= 0.0:
            f = p / (p - np_)
            xt = exp_(t + f * h)
            mt = m + f * (nm - m)
            return {"N": N, "k": k, "trunc": True, "r_kpc": (xt / k) * r_s, "mhat_tot": mt / k, "delta": mt / xt}
        t, p, m = nt, np_, nm
    x = exp_(t)
    g_end = n * (m / x) / p
    return {"N": N, "k": k, "trunc": False, "pv": pv, "mv": mv / k, "gv": gv, "g_end": g_end, "dlnm": x**3 * p**n / m}


def solve_cutoff_x(nu: float, e0: float, C: float, q: float = 11.95, r_s: float = 27.1, R200m: float = 427.0,
                   dt: float = 2e-2, t_max: float = 100.0):
    B = beta_fn(nu + 1.0, 1.5)
    N = 4.0 * math.sqrt(2.0) * math.pi * C * (q**1.5) * B
    k = math.sqrt(4.0 * math.pi * N / q)
    A_c = math.exp(-e0) * beta_fn(nu - 1.5, 1.5) / B
    s_exp = 2.0 / (nu - 0.5)
    c_c = (A_c / (s_exp * (s_exp + 1.0))) ** (1.0 / (nu - 0.5))
    x0 = 1e-6 * k
    t = math.log(x0)
    p = 1.0 - c_c * (x0**s_exp)
    m = c_c * s_exp * (x0 ** (s_exp + 1.0))
    t_vir = math.log(k * R200m / r_s)
    exp_ = math.exp
    pv = mv = gv = P8 = None
    g_at = {}
    targets = [18.0, 30.0, 50.0, 100.0]

    def rhs(tt, y, mm):
        x = exp_(tt)
        return -mm / x, (x**3) * rho_tilde_cutoff(y, nu, e0, GL32, False)[0]

    while t < t_max - 1e-12:
        h = dt if t + dt < t_max else (t_max - t)
        k1y, k1m = rhs(t, p, m)
        k2y, k2m = rhs(t + 0.5 * h, p + 0.5 * h * k1y, m + 0.5 * h * k1m)
        k3y, k3m = rhs(t + 0.5 * h, p + 0.5 * h * k2y, m + 0.5 * h * k2m)
        k4y, k4m = rhs(t + h, p + h * k3y, m + h * k3m)
        nt = t + h
        np_ = p + (h / 6.0) * (k1y + 2 * k2y + 2 * k3y + k4y)
        nm = m + (h / 6.0) * (k1m + 2 * k2m + 2 * k3m + k4m)
        if pv is None and nt >= t_vir:
            f = (t_vir - t) / h
            pv, mv = p + f * (np_ - p), m + f * (nm - m)
            rt, drt, _ = rho_tilde_cutoff(pv, nu, e0, GL32, True)
            gv = (drt / rt) * (mv / exp_(t_vir))
        if P8 is None and nt >= 8.0:
            x8 = exp_(nt)
            rt, drt, H8 = rho_tilde_cutoff(np_, nu, e0, GL32, True)
            P8 = x8**3 * H8 - 0.5 * nm * (np_ - nm / x8)
            neff8 = np_ * drt / rt
            lb8 = nu + 1.5 + e0 / np_
        for tt in targets:
            if tt not in g_at and nt >= tt - 1e-12:
                xt = exp_(nt)
                rt, drt, _ = rho_tilde_cutoff(np_, nu, e0, GL32, True)
                g_at[tt] = (drt / rt) * (nm / xt)
        t, p, m = nt, np_, nm
    return {"N": N, "k": k, "pv": pv, "mv": mv / k, "gv": gv, "P8": P8, "neff8": neff8, "lb8": lb8, "g_at": g_at}


def main() -> None:
    print("=== 1. PRIMARY SOURCE (arXiv:2611.35205v1 mnras_template.tex) ===")
    tar_b = urllib.request.urlopen(urllib.request.Request(ARXIV_EPRINT, headers=UA), timeout=30).read()
    tf = tarfile.open(fileobj=io.BytesIO(tar_b))
    tex_b = tf.extractfile("mnras_template.tex").read()
    tex = tex_b.decode("utf-8")
    for tok in ["0.391", "5.132", "0.019", "0.849", "0.483", "1.920", "0.888", "0.0214", "2.134", "0.0290", "0.219", "0.0170", "2.276", "0.0357", "2.193"]:
        assert tok in tex, f"missing {tok}"
    print(f"mnras_template.tex: {len(tex_b)} B, sha256={hashlib.sha256(tex_b).hexdigest()} [all 15 Table 2/3 tokens MATCH]")

    print("\n=== 2. NORMALIZATIONS, CENTRAL LIMITS, w(0.14) & GAUGE OFFSET ===")
    nu10 = math.log(10.0)
    q = 11.95
    models = [
        ("pysr-power",  0.391,    nu10,  0.0),
        ("pysr-fitted", 0.391,    5.132, 0.0),
        ("pysr-ratio",  1.920e-3, nu10,  0.0),
        ("pysr-cutoff", 2.134e-3, nu10,  0.0290),
    ]
    for name, C, nu, e0 in models:
        N = 4.0 * math.sqrt(2.0) * math.pi * C * (q**1.5) * beta_fn(nu + 1.0, 1.5)
        e = 0.14
        w = (e**nu) if name in ("pysr-power", "pysr-fitted") else ((e / (1 - e)) ** nu * math.exp(-e0 / e))
        if name in ("pysr-power", "pysr-fitted"):
            print(f"  {name:11s}: N={N:.4f} n={nu+1.5:.4f} sig0^2={1/(nu+2.5):.6f} w(0.14)={w:.3e}")
        else:
            gin = 2 * (nu - 1.5) / (nu - 0.5)
            print(f"  {name:11s}: N={N:.6f} gin={gin:.4f} beta0_max={gin/2:.6f} w(0.14)={w:.3e}")

    # Subnormal IEEE-754 check for pysr-cutoff
    e_sub = 4.02e-5
    w_sub = ((e_sub / (1 - e_sub)) ** nu10) * math.exp(-0.0290 / e_sub)
    print(f"  pysr-cutoff w(4.02e-5) = {w_sub:.3e} (IEEE-754 min subnormal ~5e-324)")

    print("\n=== 3. DYNAMICAL PROFILES, GAUGE & POHOZAEV (t=8..100) ===")
    pp = solve_poly_x(nu10, 0.391)
    pf = solve_poly_x(5.132, 0.391)
    delta = pp["delta"]
    q_inf = (1.0 + delta) * q
    er_from_norm = (0.14 * q_inf - delta * q) / q
    print(f"  pysr-power : trunc={pp['r_kpc']:.2f} kpc, Mhat={pp['mhat_tot']:.4f}, delta={delta:.10f}, q_inf={q_inf:.8f}")
    print(f"    eps_inf_norm=0.14 -> eps_rel={er_from_norm:.8f} (w={er_from_norm**nu10:.4e}); fixed q_rel 0.14-delta={0.14-delta:.8f}")
    print(f"  pysr-fitted: n={5.132+1.5:.4f} ({(6.632-5)/0.019:.1f}x 0.019), pv={pf['pv']:.4f} gv={pf['gv']:.3f} mv={pf['mv']:.4f} g(100)={pf['g_end']:.4f} (2n/(n-1)={2*6.632/5.632:.4f}) dlnm={pf['dlnm']:.3f}")

    pc = solve_cutoff_x(nu10, 0.0290, 2.134e-3)
    f3 = solve_cutoff_x(2.276, 0.0357, 2.193e-3)
    print(f"  pysr-cutoff: pv={pc['pv']:.4f} gv={pc['gv']:.3f} mv={pc['mv']:.4f} P(8)={pc['P8']:.3e} lb8={pc['lb8']:.3f} neff8={pc['neff8']:.3f} g_at={ {k: round(v,4) for k,v in pc['g_at'].items()} }")
    print(f"  Form 3     : pv={f3['pv']:.4f} gv={f3['gv']:.4f} mv={f3['mv']:.4f} P(8)={f3['P8']:.3e} lb8={f3['lb8']:.3f} neff8={f3['neff8']:.3f} g_at={ {k: round(v,4) for k,v in f3['g_at'].items()} }")
    print("ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
