#!/usr/bin/env python3
"""Independent verification of ice/20261226-112844-gavinnull-7592.

Usage: python indep_verify_7592.py <ice-7592-files-dir>
Single-threaded, pure Python stdlib (json, math, pathlib, re, urllib.request).
Does NOT execute harmonic.py, sample.py, fit.py, gaps.py, or water.py.
"""
from __future__ import annotations

import json
import math
import pathlib
import re
import sys
import urllib.request

UA = {"User-Agent": "OpenSciLang-Verifier/1.0"}


def monomer_rot_consts() -> tuple[float, float, float]:
    """TIP4P rigid monomer rotational constants in cm^-1 from geometry & masses."""
    r_oh = 0.9572  # Angstrom
    half = math.radians(104.52 / 2.0)
    mO, mH = 15.9994, 1.00794
    M = mO + 2.0 * mH
    # Place O at origin, H at (+- r sin, r cos, 0)
    y_h = r_oh * math.cos(half)
    x_h = r_oh * math.sin(half)
    y_cm = (2.0 * mH * y_h) / M
    # Principal moments (u * A^2)
    I_xx = mO * y_cm**2 + 2.0 * mH * (y_h - y_cm) ** 2
    I_yy = 2.0 * mH * x_h**2
    I_zz = I_xx + I_yy
    # B [cm^-1] = h / (8 * pi^2 * c * I)
    h = 6.62607015e-34
    c_cm = 2.99792458e10
    u_kg = 1.66053906660e-27
    conv = h / (8.0 * math.pi**2 * c_cm * u_kg * 1e-20)
    return tuple(sorted((conv / I_xx, conv / I_yy, conv / I_zz), reverse=True))


def solve_linear(A: list[list[float]], b: list[float]) -> list[float]:
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for i in range(n):
        piv = max(range(i, n), key=lambda r: abs(M[r][i]))
        M[i], M[piv] = M[piv], M[i]
        d = M[i][i]
        M[i] = [v / d for v in M[i]]
        for r in range(n):
            if r != i:
                f = M[r][i]
                M[r] = [M[r][c] - f * M[i][c] for c in range(n + 1)]
    return [M[i][n] for i in range(n)]


def invert_mat(A: list[list[float]]) -> list[list[float]]:
    n = len(A)
    cols = [solve_linear(A, [1.0 if i == j else 0.0 for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def ols(X: list[list[float]], y: list[float]) -> tuple[list[float], list[float], float]:
    n, p = len(y), len(X[0])
    XtX = [[sum(X[k][i] * X[k][j] for k in range(n)) for j in range(p)] for i in range(p)]
    Xty = [sum(X[k][i] * y[k] for k in range(n)) for i in range(p)]
    beta = solve_linear(XtX, Xty)
    resid = [y[k] - sum(X[k][i] * beta[i] for i in range(p)) for k in range(n)]
    s2 = sum(r * r for r in resid) / (n - p)
    inv = invert_mat(XtX)
    se = [math.sqrt(max(0.0, s2 * inv[i][i])) for i in range(p)]
    return beta, se, math.sqrt(s2)


def parse_harmonic(p: pathlib.Path) -> list[dict]:
    lines = [l.strip() for l in p.read_text(encoding="utf-8").splitlines() if l.strip()]
    hdr = lines[0].split()
    out = []
    for l in lines[1:]:
        parts = l.split()
        d = dict(zip(hdr, parts))
        for k in ("n", "n_imag"):
            d[k] = int(d[k])
        for k in ("E_file", "E_relaxed", "resid", "nu_min", "nu_max", "removed_max", "zpe", "F50", "F100", "F150", "zpe_D", "FD150"):
            d[k] = float(d[k])
        out.append(d)
    return out


def parse_samples(d: pathlib.Path, prefix: str, wc_file: pathlib.Path) -> list[dict]:
    rows = []
    for origin, fn in (("noice", f"{prefix}-samples-noice.txt"), ("ice", f"{prefix}-samples-ice.txt")):
        lines = [l.strip() for l in (d / fn).read_text(encoding="utf-8").splitlines() if l.strip()]
        hdr = lines[0].split()
        for l in lines[1:]:
            parts = l.split()
            r = dict(zip(hdr, parts))
            rows.append({
                "origin": origin,
                "is_start": r["sample"] == "start",
                "sample": r["sample"],
                "E": float(r["E"]),
                "F150": float(r["F150"]),
            })
    wc_lines = [l.strip() for l in wc_file.read_text(encoding="utf-8").splitlines() if l.strip()]
    assert len(wc_lines) == len(rows), f"{len(wc_lines)} != {len(rows)}"
    for r, wl in zip(rows, wc_lines):
        m_hb = re.search(r"hydrogen bonds\s+(\d+)", wl)
        m_lg = re.search(r"largest group\s+(\d+)", wl)
        m_e = re.search(r"E\s*=\s*(-?\d+\.\d+)", wl)
        assert abs(float(m_e.group(1)) - r["E"]) < 1e-3, (m_e.group(1), r["E"])
        r["hb"] = int(m_hb.group(1))
        r["lg"] = int(m_lg.group(1))
        r["ice"] = "ice core: yes" in wl
    return rows


def main() -> None:
    d = pathlib.Path(sys.argv[1])
    print("=== 1. CROSSREF & MONOMER ROTATIONAL CONSTANTS ===")
    try:
        cr = json.loads(
            urllib.request.urlopen(
                urllib.request.Request("https://api.crossref.org/works/10.1073/pnas.1914254116", headers=UA),
                timeout=20,
            ).read().decode("utf-8")
        )["message"]
        print(f"  Moberg 2019: {cr.get('title', [''])[0]}, vol={cr.get('volume')}, published={cr.get('published')}")
    except Exception as e:
        print(f"  Crossref error: {type(e).__name__}: {e}")
    ba, bb, bc = monomer_rot_consts()
    print(f"  TIP4P monomer B_A,B_B,B_C = ({ba:.2f}, {bb:.2f}, {bc:.2f}) cm^-1")

    print("\n=== 2. HARMONIC-OUT.TXT SUMMARY & DIFFERENCE TABLE ===")
    hrows = parse_harmonic(d / "harmonic-out.txt")
    print(f"  n_structures={len(hrows)}, max_n_imag={max(r['n_imag'] for r in hrows)}, min_nu={min(r['nu_min'] for r in hrows):.2f}, max_removed={max(r['removed_max'] for r in hrows):.2f}")

    for model in ("tip4p", "tip4p-2005", "tip4p-ice"):
        sizes = (90, 123, 150, 175, 200, 293) if model == "tip4p" else (90, 123, 150)
        for n in sizes:
            sub = [r for r in hrows if r["model"] == model and r["n"] == n]
            noice = [r for r in sub if "-ice" not in r["file"].replace("tip4p-ice", "TI").replace("from-tip4p-ice", "FTI")]
            ice = [r for r in sub if "-ice" in r["file"].replace("tip4p-ice", "TI").replace("from-tip4p-ice", "FTI")]
            ni = min(noice, key=lambda r: r["E_relaxed"])
            ic = min(ice, key=lambda r: r["E_relaxed"])
            dE = ic["E_relaxed"] - ni["E_relaxed"]
            dZ = dE + (ic["zpe"] - ni["zpe"])
            d50 = dE + (ic["F50"] - ni["F50"])
            d100 = dE + (ic["F100"] - ni["F100"])
            d150 = dE + (ic["F150"] - ni["F150"])
            dD = dE + (ic["FD150"] - ni["FD150"])
            pct = (1.0 - d150 / dE) * 100.0 if dE > 0 else float("nan")
            print(f"  {model:10s} n={n:3d}: dE={dE:+6.1f}, dE+dZ={dZ:+6.1f}, dF50={d50:+6.1f}, dF100={d100:+6.1f}, dF150={d150:+6.1f}, D2O={dD:+6.1f}, cut={pct:.1f}%")

    # Free-energy-selected n=90 (TIP4P) and n=150 (all 3)
    for model, n in (("tip4p", 90), ("tip4p", 150), ("tip4p-2005", 150), ("tip4p-ice", 150)):
        sub = [r for r in hrows if r["model"] == model and r["n"] == n]
        noice = [r for r in sub if "-ice" not in r["file"].replace("tip4p-ice", "TI").replace("from-tip4p-ice", "FTI")]
        ice = [r for r in sub if "-ice" in r["file"].replace("tip4p-ice", "TI").replace("from-tip4p-ice", "FTI")]
        ni_f = min(noice, key=lambda r: r["E_relaxed"] + r["F150"])
        ic_f = min(ice, key=lambda r: r["E_relaxed"] + r["F150"])
        print(f"  F150-selected {model:10s} n={n:3d}: dF150={(ic_f['E_relaxed']+ic_f['F150'])-(ni_f['E_relaxed']+ni_f['F150']):+.1f} (ni={ni_f['file']}, ic={ic_f['file']})")

    print("\n=== 3. NEARBY MINIMA OLS REGRESSIONS ===")
    for label, prefix, wc in (
        ("TIP4P", "tip4p-n90", "water-check-tip4p.txt"),
        ("TIP4P/Ice", "tip4p-ice-n90", "water-check-tip4p-ice.txt"),
    ):
        rows = parse_samples(d, prefix, d / wc)
        n_ice = sum(r["ice"] for r in rows)
        print(f"  {label}: total={len(rows)}, ice={n_ice}, noice={len(rows)-n_ice}")
        st_ni = next(r for r in rows if r["is_start"] and r["origin"] == "noice")
        st_ic = next(r for r in rows if r["is_start"] and r["origin"] == "ice")
        for ref_name, ref_fn, cmp_fn in (
            ("(i) ice<10", lambda r: not r["ice"], lambda r: r["ice"]),
            ("(ii) from_noice", lambda r: r["origin"] == "noice", lambda r: r["origin"] == "ice"),
        ):
            ref = [r for r in rows if ref_fn(r)]
            cmp_ = [r for r in rows if cmp_fn(r)]
            X1 = [[1.0, r["E"]] for r in ref]
            y = [r["F150"] for r in ref]
            beta1, se1, rmse1 = ols(X1, y)
            a, b = beta1
            res_cmp = [r["F150"] - (a + b * r["E"]) for r in cmp_]
            rbar = sum(res_cmp) / len(res_cmp)
            r0 = st_ni["F150"] - (a + b * st_ni["E"])
            r_pair = (st_ic["F150"] - (a + b * st_ic["E"])) - r0
            de_star = (r0 - rbar) / (1.0 + b)
            # HB regression
            X2 = [[1.0, r["E"], float(r["hb"])] for r in ref]
            beta2, _, _ = ols(X2, y)
            res_hb = [r["F150"] - (beta2[0] + beta2[1] * r["E"] + beta2[2] * r["hb"]) for r in cmp_]
            max_ref_e = max(r["E"] for r in ref)
            n_ext = sum(1 for r in cmp_ if r["E"] > max_ref_e)
            print(
                f"    {ref_name:15s}: b={b:.4f}+-{se1[1]:.4f}, se_res={rmse1:.2f}, "
                f"mean_res={rbar:+.1f} [{min(res_cmp):+.1f},{max(res_cmp):+.1f}], "
                f"HB_res={sum(res_hb)/len(res_hb):+.1f}, pair_res={r_pair:+.1f}, "
                f"r0={r0:+.1f}, dE*={de_star:.2f}, extrap={n_ext}/{len(cmp_)}"
            )
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
