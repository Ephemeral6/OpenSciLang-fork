#!/usr/bin/env python3
"""Independent verification of pool/legacy-4423be796255 (bifurcation-01baa3d6b138).

Sun et al., J. Phys.: Conf. Ser. 3370 (2026) 012009 (DOI: 10.1088/1742-6596/3370/1/012009).
Pure Python stdlib (fractions.Fraction, math, json, urllib.request). Single-threaded, <5s.
Does NOT execute upstream code.
"""
from __future__ import annotations

import json
import math
import urllib.request
from fractions import Fraction as F

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def build_system(a1: F, a2: F, a3: F, a4: F, x3: F, x2: F, x1: F):
    xa = a2 * x3 / (a2 - a1)
    xb = (a2 * x3 - a3 * x2) / (a2 - a3)
    xc = (a3 * x2 - a4 * x1) / (a3 - a4)
    assert -x3 < -xa < xa < x3 < xb < x2 < xc < x1
    pieces = [
        (-x3, -xa, a2, -x3),
        (-xa, xa, a1, F(0)),
        (xa, xb, a2, x3),
        (xb, xc, a3, x2),
        (xc, x1, a4, x1),
    ]
    # Check continuity of F(x) at junctions
    for i in range(4):
        _, hi, aL, zL = pieces[i]
        lo, _, aR, zR = pieces[i + 1]
        assert hi == lo and aL * (hi - zL) == aR * (lo - zR)

    def F_val(x: F) -> F:
        for lo, hi, a, z in pieces:
            if x <= hi:
                return a * (x - z)
        return pieces[-1][2] * (x - pieces[-1][3])

    def F_float(x: float) -> float:
        for lo, hi, a, z in pieces:
            if x <= float(hi):
                return float(a) * (x - float(z))
        a, z = pieces[-1][2], pieces[-1][3]
        return float(a) * (x - float(z))

    def V_val(x: F) -> F:
        if x >= 0:
            v = F(0)
            for lo, hi, a, z in pieces[1:]:
                l, u = max(lo, F(0)), min(hi, x)
                if u > l:
                    v += a * ((u - z) ** 2 - (l - z) ** 2) / 2
            return v
        v = F(0)
        for lo, hi, a, z in pieces[:2]:
            l, u = max(lo, x), min(hi, F(0))
            if u > l:
                v -= a * ((u - z) ** 2 - (l - z) ** 2) / 2
        return v

    return pieces, F_val, F_float, V_val, (xa, xb, xc)


def gl_quad(func, a: float, b: float, n: int = 32) -> float:
    """Composite Gauss-Legendre 8-point quadrature over [a, b]."""
    pts = (
        -0.96028985649753623,
        -0.79666647741362674,
        -0.52553240991632899,
        -0.18343464249564980,
        0.18343464249564980,
        0.52553240991632899,
        0.79666647741362674,
        0.96028985649753623,
    )
    wts = (
        0.10122853629037626,
        0.22238103445337447,
        0.31370664587788729,
        0.36268378337836198,
        0.36268378337836198,
        0.31370664587788729,
        0.22238103445337447,
        0.10122853629037626,
    )
    h = (b - a) / n
    tot = 0.0
    for k in range(n):
        c = a + (k + 0.5) * h
        half = 0.5 * h
        tot += half * sum(w * func(c + half * p) for p, w in zip(pts, wts))
    return tot


def analyze_config(name: str, a1: F, a2: F, a3: F, a4: F, x3: F, x2: F, x1: F, h: F, rho: F, delta: F):
    pieces, F_val, F_float, V_val, (xa, xb, xc) = build_system(a1, a2, a3, a4, x3, x2, x1)
    VL, VR = V_val(-x3), V_val(x1)
    yL2, yR2 = 2 * h - 2 * VL, 2 * h - 2 * VR
    vmax = max(V_val(p) for p in (-x3, -xa, F(0), xa, x3, xb, x2, xc, x1))
    gap = -rho * (yL2 + yR2) - (-2 * rho * yR2)
    print(f"\n=== CONFIG: {name} ===")
    print(f"  xa,xb,xc = ({xa}, {xb}, {xc})")
    print(f"  V(-x3*)={VL}, V(0)={V_val(F(0))}, V(x3*)={V_val(x3)}, V(x2*)={V_val(x2)}, V(x1*)={VR}, maxV={vmax}")
    print(f"  h={h} > maxV: {h > vmax}; yL^2={yL2}, yR^2={yR2}")
    print(f"  impact term: paper={-2*rho*yR2}, two-boundary={-rho*(yL2+yR2)}, gap={gap}")

    # Piecewise V(x) float helper for fast quadrature
    pinfo = [(float(lo), float(hi), float(a), float(z), float(V_val(lo))) for lo, hi, a, z in pieces]

    def Vf(x: float) -> float:
        for lo, hi, a, z, vlo in pinfo:
            if x <= hi:
                return vlo + 0.5 * a * ((x - z) ** 2 - (lo - z) ** 2)
        lo, hi, a, z, vlo = pinfo[-1]
        return vlo + 0.5 * a * ((x - z) ** 2 - (lo - z) ** 2)

    hf = float(h)
    T = 2.0 * sum(gl_quad(lambda s: 1.0 / math.sqrt(2.0 * hf - 2.0 * Vf(s)), lo, hi, 16) for lo, hi, _, _, _ in pinfo)
    dTdh = -2.0 * sum(gl_quad(lambda s: (2.0 * hf - 2.0 * Vf(s)) ** (-1.5), lo, hi, 16) for lo, hi, _, _, _ in pinfo)
    I1 = 2.0 * sum(gl_quad(lambda s: math.sqrt(2.0 * hf - 2.0 * Vf(s)), lo, hi, 16) for lo, hi, _, _, _ in pinfo)
    w = 2.0 * math.pi / T

    # Time t(x) from x=x1* (t=0, y<0) to x=-x3* (t=T/2) via exact piecewise integration of dt = -dx / sqrt(2h-2V)
    # Using Gauss-Legendre in x (since y dt = dx, I3(0..T/2) = int_{x1*}^{-x3*} sin(w t(x)) dx = -int_{-x3*}^{x1*} sin(w t(x)) dx).
    # Wait: for t in [T/2, T] (x from -x3* to x1*, y>0): y dt = +dx, t(x) = T - t_first(x)
    # So I3 = int_{T/2}^{T} y sin(w t) dt = int_{-x3*}^{x1*} sin(w (T - t_first(x))) dx = -int_{-x3*}^{x1*} sin(w t_first(x)) dx
    # Build cumulative time to each piece boundary going from right (x1*) to left (-x3*)
    cum_t = {}
    t_acc = 0.0
    for lo, hi, a, z, vlo in reversed(pinfo):
        cum_t[hi] = t_acc
        t_acc += gl_quad(lambda s: 1.0 / math.sqrt(2.0 * hf - 2.0 * Vf(s)), lo, hi, 16)
        cum_t[lo] = t_acc

    def t_first(x: float) -> float:
        for lo, hi, a, z, vlo in reversed(pinfo):
            if x >= lo:
                return cum_t[hi] + gl_quad(lambda s: 1.0 / math.sqrt(2.0 * hf - 2.0 * Vf(s)), x, hi, 8)
        return t_acc

    I3 = -sum(gl_quad(lambda s: math.sin(w * t_first(s)), lo, hi, 16) for lo, hi, _, _, _ in pinfo)
    rf, df = float(rho), float(delta)
    c_paper = 2.0 * rf * float(yR2) + df * I1
    c_corr = rf * float(yL2 + yR2) + df * I1
    f_paper = c_paper / (2.0 * abs(I3))
    f_corr = c_corr / (2.0 * abs(I3))
    print(f"  T(h)={T:.12f}, dT/dh={dTdh:.6f}, omega={w:.12f}")
    print(f"  I1={I1:.12f}, I3={I3:.12f}")
    print(f"  f_paper={f_paper:.9f}, f_corr={f_corr:.9f}, M_corr(f=0)={-c_corr:.9f}, M_paper(f=0)={-c_paper:.9f}")

    # Direct I2 check at t0=0.3
    t0 = 0.3
    I2_dir = sum(
        gl_quad(lambda s: -math.cos(w * (t_first(s) + t0)) + math.cos(w * (T - t_first(s) + t0)), lo, hi, 16)
        for lo, hi, _, _, _ in pinfo
    )
    print(
        f"  t0=0.3: I2_dir={I2_dir:.12f}, -2*sin(wt0)*I3={-2.0*math.sin(w*t0)*I3:.12f}, "
        f"Eq11(n=1)={2.0*math.sin(w*t0)*I3:.12f}"
    )

    # Independent RK4 in x-parameterization (w=y^2, s=sign(y)): dt/dx = s/sqrt(w), dw/dx = -2F(x)+2eps*(f*cos(w*(t+t0))-delta*s*sqrt(w))
    def one_cycle_dH_over_eps(eps: float, f: float, t0: float, nsub: int = 80) -> float:
        t = 0.0
        wvar = float(yR2)
        # First half: x1* -> -x3* (s = -1)
        for lo, hi, a, z, _ in reversed(pinfo):
            dx = (lo - hi) / nsub
            x = hi
            for _ in range(nsub):
                def rhs(xx, tt, ww):
                    sq = math.sqrt(ww)
                    return -1.0 / sq, -2.0 * a * (xx - z) + 2.0 * eps * (f * math.cos(w * (tt + t0)) + delta_f * sq)
                delta_f = df
                k1t, k1w = rhs(x, t, wvar)
                k2t, k2w = rhs(x + 0.5 * dx, t + 0.5 * dx * k1t, wvar + 0.5 * dx * k1w)
                k3t, k3w = rhs(x + 0.5 * dx, t + 0.5 * dx * k2t, wvar + 0.5 * dx * k2w)
                k4t, k4w = rhs(x + dx, t + dx * k3t, wvar + dx * k3w)
                t += dx * (k1t + 2 * k2t + 2 * k3t + k4t) / 6.0
                wvar += dx * (k1w + 2 * k2w + 2 * k3w + k4w) / 6.0
                x += dx
        # Left impact
        wvar *= (1.0 - eps * rf) ** 2
        # Second half: -x3* -> x1* (s = +1)
        for lo, hi, a, z, _ in pinfo:
            dx = (hi - lo) / nsub
            x = lo
            for _ in range(nsub):
                def rhs(xx, tt, ww):
                    sq = math.sqrt(ww)
                    return 1.0 / sq, -2.0 * a * (xx - z) + 2.0 * eps * (f * math.cos(w * (tt + t0)) - df * sq)
                k1t, k1w = rhs(x, t, wvar)
                k2t, k2w = rhs(x + 0.5 * dx, t + 0.5 * dx * k1t, wvar + 0.5 * dx * k1w)
                k3t, k3w = rhs(x + 0.5 * dx, t + 0.5 * dx * k2t, wvar + 0.5 * dx * k2w)
                k4t, k4w = rhs(x + dx, t + dx * k3t, wvar + dx * k3w)
                t += dx * (k1t + 2 * k2t + 2 * k3t + k4t) / 6.0
                wvar += dx * (k1w + 2 * k2w + 2 * k3w + k4w) / 6.0
                x += dx
        # Right impact
        wvar *= (1.0 - eps * rf) ** 2
        dH = 0.5 * wvar + float(VR) - hf
        return dH / eps

    for eps in (1e-3, 5e-4):
        print(f"  f=0, eps={eps}: dH/eps={one_cycle_dH_over_eps(eps, 0.0, 0.0):.6f}")
    if name == "right-deeper":
        print(f"  f=1, t0=T/4, eps=5e-4: dH/eps={one_cycle_dH_over_eps(5e-4, 1.0, 0.25 * T):.6f}, M_corr={-c_corr - 2*I3:.6f}, M_paper={-c_paper + 2*I3:.6f}")
    else:
        fm = 0.5 * (f_paper + f_corr)
        # Peak occurs near w*t0 = pi/2 (since I3 < 0, -2 f I3 sin(wt0) > 0)
        t_pk = 0.5 * math.pi / w
        for eps in (1e-3, 5e-4, 2.5e-4):
            best = max(one_cycle_dH_over_eps(eps, fm, t_pk + dt) for dt in (-0.01, -0.005, 0.0, 0.005, 0.01))
            print(f"  f_mid={fm:.6f}, eps={eps}: max dH/eps={best:.6f}")
        print(f"  M_corr_max={-c_corr + 2*fm*abs(I3):.6f}, M_paper_max={-c_paper + 2*fm*abs(I3):.6f}")


def main() -> None:
    print("=== 1. CROSSREF METADATA ===")
    try:
        cr = json.loads(
            urllib.request.urlopen(
                urllib.request.Request("https://api.crossref.org/works/10.1088/1742-6596/3370/1/012009", headers=UA),
                timeout=20,
            )
            .read()
            .decode("utf-8")
        )["message"]
        print(f"  title={cr.get('title', [''])[0]}, container={cr.get('container-title', [''])[0]}, vol={cr.get('volume')}, page={cr.get('page')}, published={cr.get('published')}")
    except Exception as e:
        print(f"  Crossref error: {type(e).__name__}: {e}")

    print("\n=== 2. EXACT IMPACT JUMP IDENTITY ===")
    e, r, y = F(3, 100), F(9, 5), F(7, 5)
    lhs = ((1 - e * r) * y) ** 2 / 2 - y ** 2 / 2
    rhs = -e * r * y ** 2 + e ** 2 * r ** 2 * y ** 2 / 2
    assert lhs == rhs
    print(f"  eps=3/100, rho=9/5, y=7/5: jump={lhs}, exact identity match={lhs == rhs}")

    analyze_config("right-deeper", F(-1), F(1), F(-1), F(1), F(1, 2), F(1), F(2), F(1, 2), F(9, 5), F(1, 4))
    analyze_config("left-deeper", F(-1), F(1), F(-1), F(1, 9), F(1, 2), F(1), F(2), F(1, 2), F(9, 5), F(1, 4))
    print("\nALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
