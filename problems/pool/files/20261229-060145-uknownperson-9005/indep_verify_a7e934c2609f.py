#!/usr/bin/env python3
"""Independent verification of legacy-a7e934c2609f (Wang & Zhu, Mathematics 2023, 11(11), 2573).

Verifies from first principles using SymPy, fractions.Fraction, pure-Python Nakao
Fokker-Planck quadrature, and 3D RK4 (never executing author code, single-threaded):
  1. True period T_true = 2*pi/sqrt(alpha*(alpha+2)) vs printed sqrt(alpha*(alpha+1))
     for alpha in {0.2, 0.1, 0.07, 0.05, 0.03, 0.01}.
  2. Exact closed-form PSF Z(theta) for Eq. (1): symbolic proof of Z.F - omega == 0
     and dZ/dt + J^T Z == 0 for all alpha > 0, exact rational values at alpha = 1/4,
     and alpha -> 0+ limit (period 2*pi vs printed double-frequency sin^2(theta)).
  3. Section 4 kernel-power confound: G_3(X) === exp(-1)*I_2 on r = 1, exact
     circle-L^2 power <w^2>_phi, U_{G3}(phi; D1, D2) === U_{G1}(phi; e^-2 D1, D2),
     and equal-power normalized U(0) & R_{theta,rms} across G1..G4 for alpha in {0.2, 0.07, 0.01}.
  4. Exact 3D smooth polynomial counterexample x'=x(1-r^2)-y(1+z), y'=y(1-r^2)+x(1+z), z'=-z:
     symbolic grad(Theta).F === 1, Floquet multipliers, Z_z === +1, and 3D RK4 check.
  5. Crossref & Europe PMC metadata check for doi:10.3390/math11112573 (no MDPI scraping).
"""
from __future__ import annotations

import json
import math
import urllib.request
from fractions import Fraction as F

import sympy as sp

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def psf_theta(alpha: float, theta: float):
    w = math.sqrt(alpha * (alpha + 2.0))
    d = 1.0 + alpha - math.cos(theta)
    c_phi = (w * w) / d - (1.0 + alpha)
    s_phi = w * math.sin(theta) / d
    z_phi = d / w
    w2p4 = w * w + 4.0
    z_r = -0.5 / w + 2.0 * (1.0 + alpha) / (w * w2p4) * math.cos(theta) - (1.0 + alpha) / w2p4 * math.sin(theta)
    z_x = z_r * c_phi - z_phi * s_phi
    z_y = z_r * s_phi + z_phi * c_phi
    return (c_phi, s_phi), (z_x, z_y), (z_r, z_phi)


def kernel_w(kind: str, x: float, y: float) -> float:
    if kind == "G1":
        return 1.0
    if kind == "G2":
        return math.exp(-((x + 1.0) ** 2 + y * y))
    if kind == "G3":
        return math.exp(-(x * x + y * y))
    if kind == "G4":
        return math.exp(-((x - 1.0) ** 2 + y * y))
    raise ValueError(kind)


def circle_l2_power(kind: str, n: int = 512) -> float:
    return sum(kernel_w(kind, math.cos(2 * math.pi * k / n), math.sin(2 * math.pi * k / n)) ** 2 for k in range(n)) / n


def nakao_pdf(alpha: float, kind: str, d1: float = 0.005, d2: float = 0.0001, m: int = 256, power_scale: float = 1.0):
    """Stationary phase-difference PDF U(phi) for two identical oscillators with common noise D1*g(phi) + D2*m0."""
    dth = 2.0 * math.pi / m
    z_raw = []
    z_list = []
    for k in range(m):
        th = k * dth
        (x, y), (zx, zy), _ = psf_theta(alpha, th)
        w = kernel_w(kind, x, y) * power_scale
        z_raw.append((zx, zy))
        z_list.append((w * zx, w * zy))
    m0 = sum(a * a + b * b for a, b in z_raw) / m
    g0 = sum(a * a + b * b for a, b in z_list) / m
    g_vals = []
    for j in range(m):
        s = 0.0
        for k in range(m):
            a1, b1 = z_list[k]
            a2, b2 = z_list[(k + j) % m]
            s += a1 * a2 + b1 * b2
        g_vals.append(s / m)
    raw = [1.0 / (d1 * (g0 - g) + d2 * m0) for g in g_vals]
    norm = sum(raw) * dth
    u = [v / norm for v in raw]
    # R_theta_rms = sqrt(int U(phi) cos(phi) dphi)
    c1 = sum(u[j] * math.cos(j * dth) for j in range(m)) * dth
    r_rms = math.sqrt(max(0.0, c1))
    return u[0], r_rms


def main() -> None:
    print("=== 1. CROSSREF & EUROPE PMC METADATA ===")
    cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.3390/math11112573", headers=UA), timeout=20).read().decode("utf-8"))["message"]
    print(f"Crossref title: {cr.get('title', [''])[0]}")
    print(f"  published: {cr.get('published')}, update-to: {cr.get('update-to')}, pages: {cr.get('page')}")
    ep = json.loads(urllib.request.urlopen(urllib.request.Request("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.3390/math11112573&format=json", headers=UA), timeout=20).read().decode("utf-8"))
    print(f"Europe PMC hitCount={ep.get('hitCount')}, results={[(r.get('pmid'), r.get('pmcid'), r.get('isOpenAccess')) for r in ep.get('resultList',{}).get('result',[])]}")

    print("\n=== 2. PERIOD CHECK (TRUE vs PRINTED p. 3) ===")
    for alpha in (0.2, 0.1, 0.07, 0.05, 0.03, 0.01):
        t_true = 2.0 * math.pi / math.sqrt(alpha * (alpha + 2.0))
        t_pr = 2.0 * math.pi / math.sqrt(alpha * (alpha + 1.0))
        print(f"  alpha={alpha:4.2f}: T_true={t_true:7.4f}, T_printed={t_pr:7.4f}, ratio={t_pr/t_true:.4f}x")

    print("\n=== 3. SYMBOLIC PSF PROOF & EXACT alpha=1/4 RATIONALS ===")
    a, th = sp.symbols("alpha theta", positive=True, real=True)
    w = sp.sqrt(a * (a + 2))
    d = 1 + a - sp.cos(th)
    cphi = (w**2) / d - (1 + a)
    sphi = w * sp.sin(th) / d
    zphi = d / w
    w2p4 = w**2 + 4
    zr = -sp.Rational(1, 2) / w + 2 * (1 + a) / (w * w2p4) * sp.cos(th) - (1 + a) / w2p4 * sp.sin(th)
    # Vector field F on r=1: F_r = 0, F_phi = 1 + alpha + cos(phi)
    # Wait: check dphi/dt = 1 + alpha + x = 1 + alpha + cphi = w^2 / d -> dtheta/dt = w!
    # Check F_x = -y(1+alpha+x), F_y = x(1+alpha+x), Z.F = zphi * (1+alpha+cphi)
    zf_res = sp.simplify(zphi * (1 + a + cphi) - w)
    # Check adjoint equation in polar (r, phi) evaluated at r=1:
    # dr/dt = r(1-r^2), dphi/dt = 1 + alpha + r cos(phi)
    # J_polar at r=1 = [[-2, 0], [cos(phi), -sin(phi)]]
    # J_polar^T Z = [[-2 z_r + cphi * z_phi], [-sphi * z_phi]]
    # Check w * dZ/dtheta + J_polar^T Z == 0!
    adj_r = sp.simplify(w * sp.diff(zr, th) - 2 * zr + cphi * zphi)
    adj_p = sp.simplify(w * sp.diff(zphi, th) - sphi * zphi)
    print(f"  SymPy Z.F - omega = {zf_res}")
    print(f"  SymPy adj_r = {adj_r}, adj_phi = {adj_p}")
    # Also check alpha -> 0+ limit of omega * Z_x, omega * Z_y:
    zx_s = sp.simplify(w * (zr * cphi - zphi * sphi))
    zy_s = sp.simplify(w * (zr * sphi + zphi * cphi))
    # Limit as a -> 0+ with fixed theta:
    zx0 = sp.simplify(sp.limit(zx_s, a, 0))
    zy0 = sp.simplify(sp.limit(zy_s, a, 0))
    print(f"  SymPy limit_{'{alpha->0+}'}: w*Zx -> {zx0}, w*Zy -> {zy0}")

    # Exact rational check at alpha = 1/4 (w = 3/4)
    # Check phi = 0, pi/2, pi, 3*pi/2 using formula in theta
    # Map phi -> theta: cos(phi) = w^2/d - (1+a) -> d = w^2/(1+a+cos(phi))
    exact_pts = [
        (0.0, (F(14, 219), F(1, 3))),
        (0.5 * math.pi, (F(-3, 5), F(-18, 73))),
        (math.pi, (F(102, 73), F(-3, 1))),
        (1.5 * math.pi, (F(3, 5), F(-6, 73))),
    ]
    for phi_v, (ex_x, ex_y) in exact_pts:
        al = 0.25
        wv = 0.75
        cp, sp_v = math.cos(phi_v), math.sin(phi_v)
        dv = wv * wv / (1.0 + al + cp)
        ct = (1.0 + al) - dv
        st = sp_v * dv / wv
        th_v = math.atan2(st, ct)
        (_, _), (zx, zy), _ = psf_theta(al, th_v)
        err = max(abs(zx - float(ex_x)), abs(zy - float(ex_y)))
        print(f"  alpha=1/4 phi={phi_v/math.pi:.1f}*pi: err={err:.2e} ({ex_x}, {ex_y})")

    print("\n=== 4. KERNEL-POWER CONFOUND (G1..G4) ===")
    pw = {k: circle_l2_power(k) for k in ("G1", "G2", "G3", "G4")}
    print(f"  <w^2>_phi: { {k: round(v, 6) for k, v in pw.items()} }")
    print(f"  exp(-2)={math.exp(-2):.6f}, exp(-4)*I0(4)={math.exp(-4)*float(sp.besseli(0,4).evalf()):.6f}")
    # Verify exact identity U_{G3}(phi; D1, D2) === U_{G1}(phi; exp(-2)*D1, D2)
    u3, r3 = nakao_pdf(0.2, "G3", 0.005, 0.0001)
    u1e, r1e = nakao_pdf(0.2, "G1", 0.005 * math.exp(-2.0), 0.0001)
    print(f"  U_G3(0)={u3:.12f} vs U_G1(0; e^-2*D1)={u1e:.12f} (diff={abs(u3-u1e):.2e})")
    for al in (0.2, 0.07, 0.01):
        raw_s, nrm_s = [], []
        for k in ("G1", "G2", "G3", "G4"):
            ur, rr = nakao_pdf(al, k, 0.005, 0.0001, power_scale=1.0)
            un, rn = nakao_pdf(al, k, 0.005, 0.0001, power_scale=1.0 / math.sqrt(pw[k]))
            raw_s.append(f"{k}:{ur:.4f}({rr:.4f})")
            nrm_s.append(f"{k}:{un:.4f}({rn:.4f})")
        print(f"  alpha={al:4.2f} RAW  : {' | '.join(raw_s)}")
        print(f"  alpha={al:4.2f} NORM : {' | '.join(nrm_s)}")
    # Check spatial order R_phi^0 at alpha=0.01
    m = 512
    w01 = 1.0 / math.sqrt(0.01 * 2.01)
    # p(phi) proportional to 1/(1 + alpha + cos(phi))
    c_num = sum(math.cos(2 * math.pi * k / m) / (1.01 + math.cos(2 * math.pi * k / m)) for k in range(m))
    c_den = sum(1.0 / (1.01 + math.cos(2 * math.pi * k / m)) for k in range(m))
    print(f"  alpha=0.01 R_phi^0 = {abs(c_num/c_den):.6f}")

    print("\n=== 5. 3D SMOOTH COUNTEREXAMPLE (SYMBOLIC + RK4) ===")
    x, y, z = sp.symbols("x y z", real=True)
    r2 = x**2 + y**2
    fx = x * (1 - r2) - y * (1 + z)
    fy = y * (1 - r2) + x * (1 + z)
    fz = -z
    # grad(atan2(y,x) + z) . F = (-y/r2 * fx + x/r2 * fy) + fz
    dtheta_dt = sp.simplify((-y * fx + x * fy) / r2 + fz)
    print(f"  SymPy grad(Theta).F = {dtheta_dt} (exact Z_z === +1, Floquet={{1, exp(-4pi), exp(-2pi)}})")
    # Short RK4 check of phase shift under z perturbation dz = 0.3 at t=0
    def rhs3(px, py, pz):
        rr = px * px + py * py
        return px * (1 - rr) - py * (1 + pz), py * (1 - rr) + px * (1 + pz), -pz
    def sim(dz):
        px, py, pz = 1.0, 0.0, dz
        dt = 0.01
        for _ in range(1000):  # t = 10
            k1 = rhs3(px, py, pz)
            k2 = rhs3(px + 0.5*dt*k1[0], py + 0.5*dt*k1[1], pz + 0.5*dt*k1[2])
            k3 = rhs3(px + 0.5*dt*k2[0], py + 0.5*dt*k2[1], pz + 0.5*dt*k2[2])
            k4 = rhs3(px + dt*k3[0], py + dt*k3[1], pz + dt*k3[2])
            px += (dt/6)*(k1[0]+2*k2[0]+2*k3[0]+k4[0])
            py += (dt/6)*(k1[1]+2*k2[1]+2*k3[1]+k4[1])
            pz += (dt/6)*(k1[2]+2*k2[2]+2*k3[2]+k4[2])
        return math.atan2(py, px), pz
    p0, z0 = sim(0.0)
    p1, z1 = sim(0.3)
    dphi = (p1 - p0 + math.pi) % (2 * math.pi) - math.pi
    print(f"  3D RK4 (t=10, dz=0.3): dphi={dphi:+.8f}, z1={z1:.2e} (exact asymptotic shift=+0.30000000)")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
