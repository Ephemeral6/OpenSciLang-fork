#!/usr/bin/env python3
"""Independent verification of pool/legacy-21ea86e28c83 (Bett et al., 2026).

1. Confirms cited source lines across downloaded coupling scripts, WAVI.jl, and MITgcm files.
2. Independently recomputes all four quantitative counterexamples and passing controls
   using pure Python standard library (single-threaded, zero author code executed).
"""

import hashlib
import math
import os
import re
from fractions import Fraction as F

import sys

BASE = sys.argv[1] if len(sys.argv) > 1 else "."
COUP = os.path.join(BASE, "coupling", "David-Bett4-20th_Cent_THW_MITgcm_WAVI_coupling-cb84679")


def grep_lines(path, lo, hi):
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = f.readlines()
    return [(i, lines[i - 1].rstrip()) for i in range(max(1, lo), min(len(lines), hi) + 1)]


def rho_mdjwf(T, S, p_dbar):
    num = (
        999.843699
        + T * (7.35212840 + T * (-5.45928211e-2 + 3.98476704e-4 * T))
        + S * (2.96938239 - 7.23268813e-3 * T + 2.12382341e-3 * S)
        + p_dbar * (
            1.04004591e-2
            + 1.03970529e-7 * T * T
            + 5.18761880e-6 * S
            + p_dbar * (-3.24041825e-8 - 1.23869360e-11 * T * T)
        )
    )
    sp5 = math.sqrt(max(S, 0.0))
    t2 = T * T
    den = (
        1.0
        + T * (7.28606739e-3 + T * (-4.60835542e-5 + T * (3.68390573e-7 + 1.80809186e-10 * T)))
        + S * (2.14691708e-3 + T * (-9.27062484e-6 - 1.78343643e-10 * t2) + sp5 * (4.76534122e-6 + 1.63410736e-9 * t2))
        + p_dbar * (5.30848875e-6 + p_dbar * T * (-3.03175128e-16 * t2 - 1.27934137e-17 * p_dbar))
    )
    return num / den


def massmin(bed_z, T=1.0, S=34.7, rho0=1027.51, g=9.81, dr=20.0, hfac_min=0.01, nr=92):
    r_mwct = 20.0 * hfac_min * dr
    r_min = bed_z + r_mwct
    rf = [-k * dr for k in range(nr + 1)]
    phi = [0.0] * (nr + 1)
    for k in range(nr):
        zc = 0.5 * (rf[k] + rf[k + 1])
        p = (-zc) * rho0 * g * 1e-4
        phi[k + 1] = phi[k] + dr * g * (rho_mdjwf(T, S, p) - rho0) / rho0
    for k in range(nr):
        if rf[k + 1] < r_min <= rf[k]:
            frac = (rf[k] - r_min) / dr
            pload = (phi[k] + frac * (phi[k + 1] - phi[k])) * rho0 + g * rho0 * (frac * dr)
            return pload / g - rf[k] * rho0
    raise RuntimeError("out of grid")


def phi_gl(x, w=10.0):
    if x <= 0:
        return 0.0
    if x > 0.5 * w:
        return 1.0
    return 0.5 * (1.0 - math.cos(2.0 * math.pi * x / w))


def main():
    print("=== A. SOURCE-LINE VERIFICATION ===")
    checks = [
        ("submit_coupled.sh totalruntime", os.path.join(COUP, "Scripts", "submit_coupled.sh"), 220, 236, "totalruntime=9331200000"),
        ("driver_updated.jl d_tran/365", os.path.join(COUP, "input_WAVI", "driver_updated.jl"), 58, 108, "d_tran"),
        ("driver_updated.jl rho", os.path.join(COUP, "input_WAVI", "driver_updated.jl"), 195, 210, "917"),
        ("Params.jl 365.25", os.path.join(BASE, "wavi", "Params.jl"), 60, 78, "365.25"),
        ("run_simulation.jl clock_time_C", os.path.join(BASE, "wavi", "run_simulation.jl"), 170, 182, "clock_time_C"),
        ("STREAMICE_OPTIONS.h smooth", os.path.join(BASE, "mitgcm", "STREAMICE_OPTIONS.h"), 18, 30, "STREAMICE_SMOOTH_FLOATATION2"),
        ("streamice_advect_thickness.F L57", os.path.join(BASE, "mitgcm", "streamice_advect_thickness.F"), 52, 62, "365."),
        ("streamice_advect_thickness.F L455-492", os.path.join(BASE, "mitgcm", "streamice_advect_thickness.F"), 455, 492, "50."),
        ("streamice_timestep.F seconds", os.path.join(BASE, "mitgcm", "streamice_timestep.F"), 92, 105, "seconds"),
        ("shelfice_step_icemass.F CML", os.path.join(BASE, "mitgcm", "shelfice_step_icemass.F"), 170, 195, "CML"),
        ("utilities.jl glen_b", os.path.join(BASE, "wavi", "utilities.jl"), 440, 470, "damage"),
        ("shelfice_init_varia.F R_MWCT", os.path.join(BASE, "mitgcm", "shelfice_init_varia.F"), 148, 158, "R_MWCT"),
    ]
    for label, path, lo, hi, needle in checks:
        hits = [(i, s) for i, s in grep_lines(path, lo, hi) if needle.lower() in s.lower()]
        print(f"  {label:38s}: {len(hits)} hit(s) -> {hits[0] if hits else 'NONE'}")

    # Check Bett 2026 XML SHA-256 and key quote
    xml_path = os.path.join(BASE, "bett2026.xml")
    with open(xml_path, "rb") as f:
        xml_b = f.read()
    print(f"  bett2026.xml sha256: {hashlib.sha256(xml_b).hexdigest()}")
    xml_txt = xml_b.decode("utf-8", errors="replace")
    for q in ["No ice shelf melting is permitted on partially grounded", "0.7", "binary", "only use the values 0", "50 m", "linear"]:
        found = q.lower() in xml_txt.lower()
        print(f"    XML contains {q!r}: {found}")

    print("\n=== B. COUNTEREXAMPLE 1: HEAT & SALT CONSERVATION ===")
    rho0, cp_w, L_i, cp_i, T_s = 1027.51, 3974.0, 334000.0, 2000.0, -20.0
    a0, c0, bp = -0.0575, 0.0901, -7.61e-4
    bed, h, hE = -500.0, 540.0, 620.0
    hf = (1028.0 / 917.0) * (-bed)
    z1, z2 = h - hf, hE - hf
    x0 = -2.0 * z1 / (z2 - z1)
    cf = 0.5 * max(0.0, 1.0 - x0)
    m_cell = 917.0 * h
    m_min = massmin(bed)
    gf = math.tanh((m_min - m_cell) * 1e5)
    p_loc = m_cell * 9.81 * 1e-4
    # Holland & Jenkins gammas for |u|=0.10 m/s, Cd=0.008, f0=-1.4e-4
    u2 = 0.008 * 0.10 * 0.10
    us = math.sqrt(u2)
    rk = 1.0 / 0.4
    gt_m = 12.5 * (13.8 ** (2 / 3)) - 6.0
    gs_m = 12.5 * (2432.0 ** (2 / 3)) - 6.0
    g_turb = math.log(u2 * 0.052 / (1.4e-4 * 5.0 * 1.95e-6)) * rk + (1.0 / (2 * 0.052) - rk)
    gt = us / (g_turb + gt_m)
    gs = us / (g_turb + gs_m)
    T, S = 1.0, 34.7
    e1, e2, e4 = rho0 * cp_w * gt, rho0 * L_i * gs, bp * p_loc + c0
    e6, e7, e8 = e4 - T, e4 - T_s, rho0 * cp_i * gs
    aqe = a0 * (e1 - e8)
    bqe = e1 * e6 - e2 + e8 * (a0 * S - e7)
    cqe = (e2 + e8 * e7) * S
    Sb = (-bqe - math.sqrt(bqe * bqe - 4 * aqe * cqe)) / (2 * aqe)
    Tb = a0 * Sb + e4
    fwf_raw = rho0 * gs * (1.0 - S / Sb)
    print(f"  h_f={hf:.3f} m, Coup_float={cf:.6f}, mass={m_cell:.0f} < massMin={m_min:.0f}, GrdFactor={gf:+.1f}")
    print(f"  Tb={Tb:.3f} C, Sb={Sb:.3f} psu, fwf_raw={fwf_raw:.6f} kg/m2/s, raw melt={-fwf_raw/917*365*86400:.2f} m ice/yr")
    for lbl, c_f, g_f in [("float(0,1)", 0.0, 1.0), ("bug1a(cf,1)", cf, 1.0), ("bug1b(0,0.5)", 0.0, 0.0)]:
        g = g_f * 0.5 + 0.5
        wavi_open = 1.0 - math.ceil(c_f)
        fwf = fwf_raw * wavi_open * g
        qh = ((-fwf * cp_i) * (Tb - T_s) - fwf * (L_i - cp_w * Tb)) * g
        fT = ((gt - fwf / rho0) * (Tb - T)) * g
        fS = ((gs - fwf / rho0) * (Sb - S)) * g
        hres = rho0 * cp_w * fT - fwf * cp_w * T + qh
        sres = rho0 * fS - fwf * S
        print(f"  {lbl:14s}: fwf={fwf:+.6f} Q_ice={qh:+8.2f} W/m2 h_res={hres:+8.2f} W/m2 s_res={sres:+9.5f} g/m2/s")
    print(f"  Bug 1a per 2x2 km cell: cooling={-e1*(Tb-T)*4e6/1e9:.3f} GW, salt_loss={-fwf_raw*Sb*4e6/1e3:.2f} kg/s, S_b/S={Sb/S*100:.2f}%")

    print("\n=== C. COUNTEREXAMPLE 2: CALENDARS ===")
    s360, s365, s36525 = F(360 * 86400), F(365 * 86400), F(36525 * 864)
    tot = F(9331200000)
    print(f"  300*360d = {int(300*s360)} s (match={tot==300*s360}), steps(20d)={int(tot/1728000)}")
    print(f"  300yr@360d -> {float(tot/s365):.6f} yr@365d ({float(tot/s365-300):+.6f} yr, {float((tot/s365-300)/300*100):+.4f}%)")
    print(f"  650yr@360d -> {float(650*s360/s365):.4f} yr@365d ({float(650*s360/s365-650):+.4f} yr)")
    print(f"  d_tran=5 (90 steps) -> {float(90*1728000/s365):.6f} yr@365d ({float((90*1728000/s365-5)*365):+.1f} d)")
    print(f"  365.25/365 = {s36525/s365} = {float(s36525/s365):.8f} ({float((s36525/s365-1)*100):+.4f}%)")

    print("\n=== D. COUNTEREXAMPLE 3: FLOTATION & 50 M FLOOR ===")
    for bz in (-500, -1000, -1400, -1500, -1600):
        hf_w = (1028.0 / 917.0) * (-bz)
        hg = massmin(bz) / 917.0
        print(f"  b={bz:5d} m: h_f={hf_w:8.3f}, h_Grd={hg:8.3f}, diff={hg-hf_w:+.3f} m")
    print(f"  PHI_GL(1.5,10)={phi_gl(1.5):.5f} ({phi_gl(1.5)*100:.2f}%), PHI_GL(2.5,10)={phi_gl(2.5):.5f}")
    print(f"  50 m floor at SMB=0.3, MR=20.0 -> +{20.0-0.3:.1f} m ice/yr = +{(20.0-0.3)*0.917:.3f} m w.e./yr")

    print("\n=== E. COUNTEREXAMPLE 4 & UNITS ===")
    glen_a_ref = 4.9e-16 * (3600 * 24 * 365.25) * 1e-9
    for D in (0.0, 0.9, 1.0, 1.1):
        print(f"  D={D}: B={(1.0-D)*(glen_a_ref**(-1/3)):.3f} Pa yr^(1/3)")
    print(f"  12 Gt/yr = {12e12/917/1e9:.3f} km^3/yr ice; 1 m ice = 0.917 m w.e.")
    print(f"  1.89e5 km^2 * 1 m ice = {1.89e11*917/1e12:.3f} Gt = {1.89e11*917/1e3/3.618e14*1000:.3f} mm SLE")
    print(f"  Grid: WAVI->MITgcm {(320-44+1)+2+1}x{(375-190+1)+2+1}, substeps={1728000//100}")


if __name__ == "__main__":
    main()
