#!/usr/bin/env python3
"""Independent verification script for Reinert et al. (2026, TC 20, 4563-4584)
and Malles et al. (2025, ESD 16, 347-377) claims audited in legacy-9868316b78a2.

Usage (pass a directory containing downloaded primary XML/JSON/Zenodo archives):
    python verify_79ng_independent.py <data_dir>

This script does NOT execute any author code. It reads archived notebooks,
GETM Fortran source, JATS XML, Crossref JSON, and NetCDF files strictly as
passive text/binary data, and runs independent analytical/numerical checks.
"""
from fractions import Fraction
import hashlib
import json
import math
import os
import re
import struct
import sys
import tarfile
import zipfile

import h5py
import numpy as np


def clean_xml(text):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", text)).strip()


def read_nc3_vars(path, wanted):
    """Minimal pure-stdlib NetCDF-3 classic (CDF1) reader."""
    buf = open(path, "rb").read()
    if buf[:4] != b"CDF\x01":
        raise ValueError("Expected NetCDF-3 CDF1 file")
    pos = 4

    def ri():
        nonlocal pos
        v = struct.unpack(">I", buf[pos : pos + 4])[0]
        pos += 4
        return v

    def rs():
        nonlocal pos
        n = ri()
        s = buf[pos : pos + n].decode("utf-8", "replace")
        pos += (n + 3) & ~3
        return s

    _numrecs = ri()
    tag = ri()
    dims = []
    if tag == 10:
        for _ in range(ri()):
            dims.append((rs(), ri()))
        tag = ri()
    if tag == 12:
        for _ in range(ri()):
            rs()
            t = ri()
            ne = ri()
            pos += ({1: 1, 2: 1, 3: 2, 4: 4, 5: 4, 6: 8}[t] * ne + 3) & ~3
        tag = ri()
    if tag != 11:
        raise ValueError(f"Expected NC_VARIABLE (11), got {tag}")
    out = {}
    for _ in range(ri()):
        name = rs()
        vdims = [dims[ri()] for _ in range(ri())]
        at = ri()
        if at == 12:
            for _ in range(ri()):
                rs()
                t = ri()
                ne = ri()
                pos += ({1: 1, 2: 1, 3: 2, 4: 4, 5: 4, 6: 8}[t] * ne + 3) & ~3
        else:
            pos += 4
        nct = ri()
        vsz = ri()
        beg = ri()
        if name in wanted:
            dt = {4: ">i4", 5: ">f4", 6: ">f8"}[nct]
            shape = tuple(length for _, length in vdims)
            arr = np.frombuffer(buf[beg : beg + vsz], dtype=dt)[: int(np.prod(shape))].reshape(shape)
            out[name] = arr
    return dims, out


def sha256_file(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def main(data_dir):
    # 1. Crossref update status
    print("[1] Crossref metadata")
    for label, fn in [("Reinert2026_TC", "cr_tc.json"), ("Malles2025_ESD", "cr_esd.json")]:
        m = json.load(open(os.path.join(data_dir, fn), encoding="utf-8"))["message"]
        print(f"  {label}: update-to={m.get('update-to')}, updated-by={m.get('updated-by')}")

    # 2. Primary JATS XML equations and passages
    print("[2] JATS XML checks")
    tc = open(os.path.join(data_dir, "tc_xml.xml"), encoding="utf-8").read()
    for eid in ("Ch1.E1", "Ch1.E2", "Ch1.E3", "Ch1.E4", "Ch1.E6", "Ch1.E7", "Ch1.E8", "Ch1.E9", "Ch1.E10"):
        m = re.search(rf'<disp-formula[^>]*id="{eid}"[^>]*>(.*?)</disp-formula>', tc, re.S)
        if m:
            print(f"  TC {eid}: {clean_xml(m.group(1))[:140]}")
    idx_miscite = tc.find("differs from the thermohaline")
    if idx_miscite >= 0:
        print(f"  TC Eq8 xref snippet: {tc[idx_miscite-70:idx_miscite+30]!r}")

    esd = open(os.path.join(data_dir, "esd_xml.xml"), encoding="utf-8").read()
    for tid in ("Ch1.T1", "Ch1.T2"):
        j = esd.find(f'<table-wrap id="{tid}"')
        end = esd.find("</table-wrap>", j)
        print(f"  ESD {tid}: {clean_xml(esd[j:end])[:420]}")

    # 3. 2D TEF files & 1D TEF_t220.nc
    print("[3] TEF NetCDF checks (Zenodo 21107642)")
    tef_files = [
        ("21.5W", "TEF_lon_047_t207_s211.nc"),
        ("20.0W", "TEF_lon_107_t207_s211.nc"),
        ("19.0W", "TEF_lon_147_t207_s211.nc"),
    ]
    for label, fn in tef_files:
        p = os.path.join(data_dir, fn)
        with h5py.File(p, "r") as f:
            T = f["T"][:]
            S = f["S"][:]
            Q = f["Q2"][:]
            q = f["q2"][:]
        dT = float(np.median(np.diff(T)))
        dS = float(np.median(np.diff(S)))
        d2 = (Q[1:, 1:] - Q[1:, :-1] - Q[:-1, 1:] + Q[:-1, :-1]) / (dT * dS)
        err_pos = float(np.nanmax(np.abs(d2 - q)))
        err_neg = float(np.nanmax(np.abs(-d2 - q)))
        int_q = float(np.nansum(q) * dS * dT) / 1e3
        Q_S_true = Q[0, :]
        Q_S_mean = Q.mean(axis=0)
        Q_T_true = Q[:, 0]
        Q_T_mean = Q.mean(axis=1)
        is_t, is_m = int(np.argmin(Q_S_true)), int(np.argmin(Q_S_mean))
        it_t, it_m = int(np.argmin(Q_T_true)), int(np.argmin(Q_T_mean))
        qnet = float(Q[0, 0]) / 1e3
        qm_s = float(Q_S_mean[0]) / 1e3
        qm_t = float(Q_T_mean[0]) / 1e3
        qout_st = qnet - float(Q_S_true[is_t]) / 1e3
        qout_sm = qm_s - float(Q_S_mean[is_m]) / 1e3
        qout_tt = qnet - float(Q_T_true[it_t]) / 1e3
        qout_tm = qm_t - float(Q_T_mean[it_m]) / 1e3
        print(f"  {fn} ({label}) sha256={sha256_file(p)[:12]}:")
        print(f"    nanmax|+d2Q2/dSdT-q2|={err_pos:.3e}, nanmax|-d2Q2/dSdT-q2|={err_neg:.3e}, int(q2)={int_q:+.4f} mSv, Q2[0,0]={qnet:+.4f} mSv")
        print(f"    S_div true={S[is_t]:.2f} (Qin={Q_S_true[is_t]/1e3:.4f}, Qout={qout_st:.4f}) vs mean={S[is_m]:.2f} (Qin={Q_S_mean[is_m]/1e3:.4f}, Qout={qout_sm:.4f}) | dQin={(abs(Q_S_mean[is_m])/abs(Q_S_true[is_t])-1)*100:+.1f}%, dQout={(qout_sm/qout_st-1)*100:+.1f}%")
        print(f"    T_div true={T[it_t]:.2f} (Qin={Q_T_true[it_t]/1e3:.4f}, Qout={qout_tt:.4f}) vs mean={T[it_m]:.2f} (Qin={Q_T_mean[it_m]/1e3:.4f}, Qout={qout_tm:.4f}) | dQin={(abs(Q_T_mean[it_m])/abs(Q_T_true[it_t])-1)*100:+.1f}%, dQout={(qout_tm/qout_tt-1)*100:+.1f}%")

    p1d = os.path.join(data_dir, "TEF_t220.nc")
    with h5py.File(p1d, "r") as f:
        lon = f["lon"][:]
        T = f["T"][:]
        Q = f["Q"][:]
        q = f["q"][:]
    dT = float(np.median(np.diff(T)))
    dQ = np.diff(Q, axis=1) / dT
    print(f"  TEF_t220.nc sha256={sha256_file(p1d)[:12]}: max|(-dQ/dT)-q|={float(np.max(np.abs(-dQ-q))):.3e}, max|(+dQ/dT)-q|={float(np.max(np.abs(dQ-q))):.3e}")
    for target in (-19.0, -19.175, -19.725):
        j = int(np.argmin(np.abs(lon - target)))
        prof = Q[j, :]
        qnet = float(prof[0]) / 1e3
        qmax = float(np.max(prof)) / 1e3
        qmin = float(np.min(prof)) / 1e3
        tmax = float(T[int(np.argmax(prof))])
        print(f"    lon={lon[j]:.4f}: Q(Tmin)={qnet:+.4f}, Qmax={qmax:+.4f} (T={tmax:.2f} C), Qmin={qmin:+.4f}, Q_PW_in={qnet-qmax:+.4f}, Q_out={qmax-qmin:+.4f} mSv")

    # 4. out_geometry_2d.nc
    print("[4] out_geometry_2d.nc area check")
    pgeo = os.path.join(data_dir, "out_geometry_2d.nc")
    dims, vs = read_nc3_vars(pgeo, {"glIceD", "areaC", "bathymetry"})
    gl = vs["glIceD"]
    ac = vs["areaC"]
    mask_ice = (gl > 0) & (gl < 1e20)
    a_f32 = float(ac[mask_ice].sum(dtype=np.float32))
    a_f64 = float(ac[mask_ice].sum(dtype=np.float64))
    print(f"  sha256={sha256_file(pgeo)[:12]}, dims={dims}, ice_cells={int(mask_ice.sum())}")
    print(f"  A_tongue(f32)={a_f32:.1f} m^2, A_tongue(f64)={a_f64:.1f} m^2 ({a_f64/1e6:.6f} km^2, +{(a_f64/1e6/1400.0-1)*100:.2f}% vs 1400 km^2)")

    # 5. Passive source checks (model_v032.zip and getm.tar.gz)
    print("[5] Passive code archive checks")
    with zipfile.ZipFile(os.path.join(data_dir, "model_v032.zip")) as z:
        for n in z.namelist():
            if n.endswith("configuration.xml"):
                for ln in z.read(n).decode("utf-8", "replace").splitlines():
                    if "rho_0" in ln or "rho_ice" in ln:
                        print(f"  config: {ln.strip()}")
            elif n.endswith(("Figure_3_melt_rate.ipynb", "Figure_6_inflow_transect.ipynb", "Figure_7_overturning.ipynb", "Figure_8_TS_transports.ipynb")):
                nb = json.loads(z.read(n).decode("utf-8", "replace"))
                base = os.path.basename(n)
                for ci, cell in enumerate(nb.get("cells", [])):
                    for ln in "".join(cell.get("source", [])).splitlines():
                        if any(k in ln for k in ("calc_bulk_values(Q[dim]", "Q_thresh =", "ds[\"meltrate\"] =", "ice_draft =", "rho0 = 1027", "rho1 = 1027", "rho_alt = 1027", "plume is")):
                            print(f"  {base} C{ci}: {ln.strip()}")
    with tarfile.open(os.path.join(data_dir, "getm.tar.gz")) as t:
        for m in t.getmembers():
            if m.name.endswith(("fluxes_under_ice.F90", "sealevel.F90")):
                txt = t.extractfile(m).read().decode("utf-8", "replace")
                base = os.path.basename(m.name)
                for i, ln in enumerate(txt.splitlines(), 1):
                    if any(k in ln for k in ("rhoi=>rho_ice", "vm = A1T", "KK-TODO: check normalization", "z = z + dtm*fwf")):
                        print(f"  {base} L{i}: {ln.strip()}")

    # 6. Analytical exact & derived checks
    print("[6] Exact analytical checks")
    sec_greg = Fraction(3600 * 24 * 3652425, 10000)
    v_1025 = Fraction(638, 1000) * 1000 * sec_greg / Fraction(10**9, 1)
    m_1025 = float(Fraction(638, 1000) * 1000 * sec_greg) / a_f64
    print(f"  Reinert melt: v_1025={float(v_1025):.3f} km^3/yr, m_1025={m_1025:.3f} m/yr, M={float(v_1025)*1.025:.3f} Gt/yr, v_fw={float(v_1025)*1.025:.3f} km^3/yr (+2.50%), v_ice={float(v_1025)*1025/920:.3f} km^3/yr, m_ice={m_1025*1025/920:.3f} m/yr (from 11.4: {11.4*1025/920:.3f}), peak_ice={104*1025/920:.2f} m/yr")
    print(f"  Sect 3.1 barotropic: 6.70 - 5.99 = {6.70-5.99:+.2f} mSv; 0.638 + 0.070 = {0.638+0.070:.3f} mSv; 0.638/0.708 = {0.638/0.708*100:.1f}%, 35.0/35.7 = {35.0/35.7*100:.2f}%")
    g = 9.81
    b_abs = -g * (1027.58 - 1027.35) / 1027.35
    fr_abs = 0.50 / math.sqrt(-b_abs * 25.0)
    b_an = -g * (27.58 - 27.35) / 27.35
    fr_an = 0.50 / math.sqrt(-b_an * 25.0)
    print(f"  Froude: full rho b={b_abs:.5f}, Fr={fr_abs:.3f}; literal anomaly b={b_an:.5f} ({abs(b_an/b_abs):.2f}x), Fr={fr_an:.3f} ({fr_abs/fr_an:.3f}x smaller)")
    sec_jul = 3600 * 24 * 365.25
    print(f"  Malles Table 1 count sum = {225+86+491+163+359} (printed 1325)")
    for lbl, gt, msv in [("GrIS_liq", 903, 28.6), ("OGGM_liq", 108, 3.4), ("GrIS_sol", 248, 8.7), ("OGGM_sol", 28, 1.0)]:
        print(f"  Malles {lbl} implied density: {gt*1e12/(msv*1e3*sec_jul):.1f} kg/m^3")
    print(f"  Malles 136 Gt/a -> {136e12/(1000*1e3*sec_jul):.3f} mSv_fw vs printed 4.4 mSv")
    print(f"  Malles Eq(3) k*d=200 m/a vs raw q_sm*(h/d)=1.25 m/d ({1.25*365.25:.2f} m/a)")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python verify_79ng_independent.py <data_dir>")
    main(sys.argv[1])
