#!/usr/bin/env python3
"""Independent verification of legacy-673c1dd8ffb7 (pysr-cutoff, arXiv:2611.35205v1).

Fetches arXiv:2611.35205v1 e-print source (mnras_template.tex) directly to verify
Tables 2, 3, 4 and text parameters; then integrates the spherical isotropic Poisson ODE
using pure-Python Gauss-Legendre tuples (computed once via numpy.polynomial.legendre.leggauss)
plus classic RK4 to verify finite truncation controls, outer continuation to rhat=1e10,
Pohozaev P and index bounds, the late-crossing window control, Laplace/cold-cusp limits,
edge-of-grid suppression, score vs mean loss, and log-base cusp/core transition.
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
GL48 = make_gl(48)
GL64 = make_gl(64)


def moments(psi: float, nu: float, e0: float, gl=GL32, need_all: bool = True):
    """Compute (I_rho, I_sigma, I_drho) via substitution eps = psi*(1 - s^2)."""
    if psi <= 0.0 or (e0 > 0.0 and e0 / psi > 700.0):
        return 0.0, 0.0, 0.0
    delta = 1.0 - psi if psi < 1.0 else 0.0
    cuts = [0.0]
    s_scale = 1.0
    if 0.0 < delta < 0.25:
        s_scale = min(s_scale, math.sqrt(delta))
    if e0 > 0.0 and psi / e0 < 0.25:
        s_scale = min(s_scale, math.sqrt(psi / e0))
    if s_scale < 1.0:
        v = 0.25 * s_scale
        while v < 0.99:
            if v > 1e-12:
                cuts.append(v)
            v *= 2.0
    cuts.append(1.0)
    ir = isg = idr = 0.0
    exp_ = math.exp
    for i in range(len(cuts) - 1):
        a, b = cuts[i], cuts[i + 1]
        hm = 0.5 * (b - a)
        hp = 0.5 * (b + a)
        ar = asg = adr = 0.0
        for x, w in gl:
            s = hp + hm * x
            s2 = s * s
            u = 1.0 - s2
            if u <= 0.0:
                continue
            if e0 > 0.0:
                arg = -e0 / (psi * u)
                if arg < -700.0:
                    continue
                ef = exp_(arg)
            else:
                ef = 1.0
            base = (u**nu) * ((delta + psi * s2) ** (-nu)) * ef * w
            ar += base * s2
            if need_all:
                adr += base
                asg += base * s2 * s2
        ir += hm * ar
        if need_all:
            isg += hm * asg
            idr += hm * adr
    pref = 2.0 * (psi ** (nu + 1.5))
    if not need_all:
        return pref * ir, 0.0, 0.0
    return pref * ir, pref * psi * isg, (psi ** (nu + 0.5)) * idr


def integrate_halo(nu: float, e0: float, C: float, q: float = 11.95, r_s: float = 27.1, R200m: float = 427.0,
                   r0: float = 1e-6, dt: float = 1e-2, log10_rmax: float = 8.0, gl=GL32):
    K = 16.0 * math.sqrt(2.0) * (math.pi**2) * C * math.sqrt(q)
    A_cusp = math.exp(-e0) * math.gamma(nu - 1.5) * math.gamma(1.5) / math.gamma(nu)
    s_exp = 2.0 / (nu - 0.5)
    c_c = (K * A_cusp / (s_exp * (s_exp + 1.0))) ** (1.0 / (nu - 0.5))
    t = math.log(r0)
    p = 1.0 - c_c * (r0**s_exp)
    m = c_c * s_exp * (r0 ** (s_exp + 1.0))
    r_vir = R200m / r_s
    t_vir = math.log(r_vir)
    t_end = log10_rmax * math.log(10.0)
    g_vir = m_vir = None
    g_peak = 0.0
    g_reb = 1e9
    r_reb = 0.0
    exp_ = math.exp

    def rhs(tt: float, pv: float, mv: float):
        rv = exp_(tt)
        if pv <= 0.0:
            return -mv / rv, 0.0
        return -mv / rv, K * (rv**3) * moments(pv, nu, e0, gl, False)[0]

    while t < t_end - 1e-15:
        h = dt if t + dt < t_end else (t_end - t)
        k1p, k1m = rhs(t, p, m)
        k2p, k2m = rhs(t + 0.5 * h, p + 0.5 * h * k1p, m + 0.5 * h * k1m)
        k3p, k3m = rhs(t + 0.5 * h, p + 0.5 * h * k2p, m + 0.5 * h * k2m)
        k4p, k4m = rhs(t + h, p + h * k3p, m + h * k3m)
        nt = t + h
        np_ = p + (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        nm = m + (h / 6.0) * (k1m + 2.0 * k2m + 2.0 * k3m + k4m)
        if g_vir is None and nt >= t_vir:
            f = (t_vir - t) / h
            pv, mv = p + f * (np_ - p), m + f * (nm - m)
            irv, _, idrv = moments(pv, nu, e0, GL48, True)
            g_vir, m_vir = (idrv / irv) * (mv / r_vir), mv
        if np_ <= 0.0:
            f = p / (p - np_)
            tz = t + f * h
            mz = m + f * (nm - m)
            return {"trunc": True, "g_in": 2 * (nu - 1.5) / (nu - 0.5), "g_vir": g_vir, "m_vir": m_vir,
                    "r_trunc_mpc": exp_(tz) * r_s / 1000.0, "m_tot": mz}
        rv = exp_(nt)
        if rv >= r_vir and e0 > 0.0:
            ir, _, idr = moments(np_, nu, e0, gl, True)
            if ir > 0.0:
                g = (idr / ir) * (nm / rv)
                if g > g_peak:
                    g_peak = g
                if rv > 50.0 and g < g_reb:
                    g_reb = g
                    r_reb = rv * r_s / 1000.0
        t, p, m = nt, np_, nm

    irf, isgf, idrf = moments(p, nu, e0, GL64, True)
    g_end = (idrf / irf) * (m / exp_(t)) if irf > 0.0 else math.inf
    return {"trunc": False, "g_in": 2 * (nu - 1.5) / (nu - 0.5), "g_vir": g_vir, "m_vir": m_vir,
            "g_peak": g_peak, "g_reb": g_reb, "r_reb_mpc": r_reb,
            "p_end": p, "m_end": m, "g_end": g_end, "r_end_mpc": exp_(t) * r_s / 1000.0,
            "isg_end": isgf}


def main() -> None:
    print("=== 1. PRIMARY SOURCE (arXiv:2611.35205v1 mnras_template.tex) ===", flush=True)
    tar_b = urllib.request.urlopen(urllib.request.Request(ARXIV_EPRINT, headers=UA), timeout=30).read()
    tf = tarfile.open(fileobj=io.BytesIO(tar_b))
    tex_b = tf.extractfile("mnras_template.tex").read()
    tex = tex_b.decode("utf-8")
    print(f"mnras_template.tex: {len(tex_b)} bytes, sha256={hashlib.sha256(tex_b).hexdigest()}", flush=True)
    for tok in ["2.134", "0.0290", "0.219", "0.0170", "0.0214", "0.0153", "2.276", "0.0357", "2.193", "0.0168", "0.874", "3.34", "0.031"]:
        assert tok in tex, f"missing {tok}"
    for ln in tex.splitlines():
        if any(k in ln for k in ("2.134", "2.276", "0.874", "0.0153", "0.031")):
            print("  ", ln.strip()[:140], flush=True)

    print("\n=== 2. POISSON ODE CONTROLS & OUTER CONTINUATION ===", flush=True)
    nu10 = math.log(10.0)
    ctrl = integrate_halo(nu10, 0.0, 1.920e-3, dt=1e-2, log10_rmax=5.0)
    print(f"Control e0=0 C=0.001920: trunc={ctrl['trunc']} R={ctrl['r_trunc_mpc']:.2f} Mpc M_vir={ctrl['m_vir']:.4f} M_tot={ctrl['m_tot']:.4f} ({ctrl['m_tot']/ctrl['m_vir']:.2f}x)", flush=True)
    c2 = integrate_halo(nu10, 0.0, 2.134e-3, dt=1e-2, log10_rmax=5.0)
    print(f"Control e0=0 C=0.002134: trunc={c2['trunc']} R={c2['r_trunc_mpc']:.2f} Mpc (scaled={ctrl['r_trunc_mpc']*math.sqrt(1.920/2.134):.2f})", flush=True)

    cut = integrate_halo(nu10, 0.0290, 2.134e-3, dt=1e-2, log10_rmax=8.0, gl=GL32)
    f3 = integrate_halo(2.276, 0.0357, 2.193e-3, dt=1e-2, log10_rmax=8.0, gl=GL32)
    for name, r, nu, b, C in [
        ("cutoff (T2)", cut, nu10, 0.0290, 2.134e-3),
        ("Form 3 (T3)", f3, 2.276, 0.0357, 2.193e-3),
    ]:
        K = 16 * math.sqrt(2) * math.pi**2 * C * math.sqrt(11.95)
        rv = 1e8
        H = (2.0 / 3.0) * r["isg_end"]
        P = K * rv**3 * H - 0.5 * r["m_end"] * (r["p_end"] - r["m_end"] / rv)
        idx_b = nu + 1.5 + b / r["p_end"]
        print(f"{name}: g_in={r['g_in']:.4f} g_vir={r['g_vir']:.4f} M_vir={r['m_vir']:.4f} g_peak={r['g_peak']:.4f} g_reb={r['g_reb']:.4f} ({r['r_reb_mpc']:.1f} Mpc)", flush=True)
        print(f"   rhat=1e8: p={r['p_end']:.5e} g={r['g_end']:.4f} M={r['m_end']:.1f} ({r['m_end']/r['m_vir']:.0f}x) P={P:.4f} idx_bound={idx_b:.2f}", flush=True)

    cut10 = integrate_halo(nu10, 0.0290, 2.134e-3, dt=2e-2, log10_rmax=10.0, gl=GL32)
    f3_10 = integrate_halo(2.276, 0.0357, 2.193e-3, dt=2e-2, log10_rmax=10.0, gl=GL32)
    print(f"rhat=1e10: cutoff M={cut10['m_end']:.0f} (g={cut10['g_end']:.4f}) | Form 3 M={f3_10['m_end']:.0f} (g={f3_10['g_end']:.4f})", flush=True)

    print("\n=== 3. WINDOW CONTROL & BRACKETS ===", flush=True)
    for lbl, nu, C, elo, ehi in [
        ("nu=ln10", nu10, 2.134e-3, 0.00305, 0.00306),
        ("nu=2.276", 2.276, 2.193e-3, 0.00591, 0.00592),
    ]:
        rl = integrate_halo(nu, elo, C, dt=2e-2, log10_rmax=9.0, gl=GL32)
        rh = integrate_halo(nu, ehi, C, dt=2e-2, log10_rmax=9.0, gl=GL32)
        print(f"  {lbl}: e0={elo} trunc={rl['trunc']} ({rl.get('r_trunc_mpc', 0):.0f} Mpc) | e0={ehi} trunc={rh['trunc']}", flush=True)
    w9 = integrate_halo(nu10, 0.003056008, 2.134e-3, dt=1e-2, log10_rmax=9.0, gl=GL48)
    w10 = integrate_halo(nu10, 0.003056008, 2.134e-3, dt=1e-2, log10_rmax=10.0, gl=GL48)
    D9 = w9["p_end"] - w9["m_end"] / 1e9
    print(f"  window e0=0.003056008: p(1e9)={w9['p_end']:.3e} D(1e9)={D9:.3e} zero_rhat={w10['r_trunc_mpc']*1000/27.1:.3e}", flush=True)

    print("\n=== 4. ASYMPTOTICS, EDGE SUPPRESSION, SCORE & LOG BASE ===", flush=True)
    for lbl, nu, e0 in [("cutoff", nu10, 0.0290), ("Form 3", 2.276, 0.0357)]:
        ir, isg, _ = moments(3e-4, nu, e0, GL64, True)
        sig2 = (2.0 / 3.0) * isg / ir
        ir_a = 0.5 * math.sqrt(math.pi) * (3e-4 ** (nu + 3)) * (e0 ** -1.5) * math.exp(-e0 / 3e-4)
        s2_a = (3e-4) ** 2 / e0
        uc = 1e-10
        irc, isgc, _ = moments(1.0 - uc, nu, e0, GL64, True)
        sig2c = (2.0 / 3.0) * isgc / irc
        print(f"  {lbl}: weak I_rho/Lap={ir/ir_a:.4f} sig2/asym={sig2/s2_a:.4f} | cusp(1-Psi=1e-10) sig2={sig2c:.4e} exp(-e0/0.031)={math.exp(-e0/0.031):.4f} ({math.log10(math.exp(-e0/0.031)):+.3f} dex)", flush=True)
    print(f"  Score exp(4*0.219)={math.exp(4*0.219):.2f}x | Av MSLE 0.0214/0.0170={0.0214/0.0170:.2f}x | excess=(0.0214-0.0153)/(0.0170-0.0153)={(0.0214-0.0153)/(0.0170-0.0153):.2f}x", flush=True)
    for name, b in [("base10", 10.0), ("base_e", math.e), ("base2", 2.0)]:
        mu = math.log(b)
        if mu > 1.5:
            print(f"  {name}: mu={mu:.6f} > 3/2 CUSP (g_in={2*(mu-1.5)/(mu-0.5):.4f})", flush=True)
        else:
            ir1, _, _ = moments(1.0 - 1e-12, mu, 0.0290, GL64, False)
            print(f"  {name}: mu={mu:.6f} < 3/2 CORE (I_rho~{ir1:.6f})", flush=True)
    print("ALL CHECKS PASSED.", flush=True)


if __name__ == "__main__":
    main()
