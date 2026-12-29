#!/usr/bin/env python3
"""Independent verification of crystals/20261226-111737-gavinnull-0022.

Usage: python indep_verify_0022.py <9r.json> <run11.json>
Single-threaded, low RAM (< 30 MB via slabbed numpy loops), < 15 s runtime.
Does NOT execute any script from the original record.
"""
from __future__ import annotations

import itertools
import json
import math
import pathlib
import sys
import time
from fractions import Fraction as F

import numpy as np


def check_combinatorics_and_distortion(c9r: dict) -> None:
    print("=== 1. ELEMENTARY PROOFS & 9r.json EXACT GEOMETRY ===")
    # (a) Sublattice of HCP has 2m atoms per cell; never equals 3
    assert all(2 * m != 3 for m in range(1, 1000))
    print("  (a) 2*m != 3 for all positive integers m: PASS")
    # (b) Classify all 8 length-3 Hagg sequences (cyclic shifts & reversal)
    seqs = list(itertools.product(["+", "-"], repeat=3))
    p1 = [s for s in seqs if len(set(s)) == 1]
    p3 = [s for s in seqs if len(set(s)) > 1]
    assert len(p1) == 2 and len(p3) == 6
    print(f"  (b) 2^3=8 length-3 Hagg sequences: period-1 (FCC)={len(p1)}, period-3 (9R & mirror)={len(p3)}")
    # (c) Index-3 sublattices of Z^3 in Hermite normal form (upper/lower row basis)
    subs = []
    for a, c, e in ((3, 1, 1), (1, 3, 1), (1, 1, 3)):
        for b in range(a):
            for d in range(a):
                for f in range(c):
                    subs.append(((a, 0, 0), (b, c, 0), (d, f, e)))
    assert len(subs) == 13
    print(f"  (c) Distinct index-3 sublattices of Z^3 (HNF): {len(subs)} == (3^3-1)/(3-1)")

    # Exact rational distortion of 9r.json basal vectors
    cell = [[F(x) for x in row] for row in c9r["cell"]]
    v1, v2 = cell[0], cell[1]
    n1 = sum(x * x for x in v1)
    n2 = sum(x * x for x in v2)
    diff_ratio = n2 / n1 - 1
    expected = F(425067689761, 4 * 10**24)
    print(f"  (d) 9r.json |v2|^2/|v1|^2 - 1 = {diff_ratio} (matches 425067689761/4e24: {diff_ratio == expected})")


def upper_9r_bound(c9r: dict, R: float = 40.0, exact_hex: bool = False) -> float:
    """Slabbed certified upper bound on energy/atom for 9r.json (dropping pairs r > R where r > 1 => V < 0)."""
    cell = np.array([[float(F(x)) for x in row] for row in c9r["cell"]], dtype=np.float64)
    atoms_frac = np.array([[float(F(x)) for x in row] for row in c9r["atoms"]], dtype=np.float64)
    if exact_hex:
        a = float(F(c9r["cell"][0][0]))
        c = float(F(c9r["cell"][2][2]))
        s3 = math.sqrt(3.0)
        cell = np.array([
            [a, 0.0, 0.0],
            [0.5 * a, 0.5 * s3 * a, 0.0],
            [0.5 * a, s3 * a / 6.0, c],
        ], dtype=np.float64)
    atoms_cart = atoms_frac @ cell
    # Bounding box for integer lattice coords (n1, n2, n3)
    inv_c = np.linalg.inv(cell)
    # Max |n_k| needed for |n @ cell + d| <= R + 1
    row_norms = np.linalg.norm(inv_c, axis=0)
    nmax = [int(math.ceil((R + 2.0) * float(row_norms[k]))) for k in range(3)]
    n1_arr = np.arange(-nmax[0], nmax[0] + 1, dtype=np.float64)
    n2_arr = np.arange(-nmax[1], nmax[1] + 1, dtype=np.float64)
    N1, N2 = np.meshgrid(n1_arr, n2_arr, indexing="ij")
    xy_base = N1[:, :, None] * cell[0] + N2[:, :, None] * cell[1]  # (n1, n2, 3)

    # Energy per atom = (1/3) * sum_{i=0..2} (1/2) * sum_{j, n != (i,0)} (r^-12 - 2 r^-6)
    # Because R > 1, every omitted pair has r > R > 1 => r^-12 - 2 r^-6 < 0, so truncating raises E.
    # For certified rounding: multiply positive r^-12 by (1+eps) and negative -2 r^-6 by (1-eps).
    eps = 1e-11
    total_s12 = 0.0
    total_s6 = 0.0
    R2 = R * R
    for n3 in range(-nmax[2], nmax[2] + 1):
        shift = n3 * cell[2]
        for i in range(3):
            for j in range(3):
                disp = xy_base + shift + (atoms_cart[j] - atoms_cart[i])
                d2 = disp[:, :, 0] ** 2 + disp[:, :, 1] ** 2 + disp[:, :, 2] ** 2
                if n3 == 0 and i == j:
                    mask = (d2 > 0.0) & (d2 <= R2)
                else:
                    mask = d2 <= R2
                if np.any(mask):
                    inv_d2 = 1.0 / d2[mask]
                    inv_d6 = inv_d2 * inv_d2 * inv_d2
                    total_s6 += float(inv_d6.sum())
                    total_s12 += float((inv_d6 * inv_d6).sum())
    # Per atom: (1/6) * (total_s12 - 2 * total_s6)
    s12_up = total_s12 * (1.0 + eps)
    s6_lo = total_s6 * (1.0 - eps)
    return (s12_up - 2.0 * s6_lo) / 6.0


def lower_fcc_bound(R: int = 50) -> tuple[float, float, float]:
    """Certified lower bound on optimal-scale FCC energy E = -A6^2 / (2 A12) using {(a,b,c): a+b+c even}."""
    # Nearest neighbor distance in {(a,b,c): a+b+c even} is sqrt(2); scale by 1/sqrt(2) -> r^2 = d2/2
    # Wait: match exact convention of fcc_lower.py: in unscaled Z^3-even, cell vol=2, circumradius=1,
    # A6_un = sum |v|^-6, A12_un = sum |v|^-12. Scale invariance preserves -A6^2/(2 A12)!
    # A6_un tail <= 2*pi * ((R-2)^-3/3 + (R-2)^-4/2 + (R-2)^-5/5) with pi <= 355/113 (Voronoi vol=2, r_circ=1 => factor 1/2 * 4*pi = 2*pi).
    R2 = R * R
    b_arr = np.arange(-R, R + 1, dtype=np.int64)
    c_arr = np.arange(-R, R + 1, dtype=np.int64)
    B, C = np.meshgrid(b_arr, c_arr, indexing="ij")
    BC2 = B * B + C * C
    even_bc = (B + C) & 1
    s6_sum = 0.0
    s12_sum = 0.0
    cnt = 0
    for a in range(-R, R + 1):
        d2 = a * a + BC2
        mask = (d2 > 0) & (d2 <= R2) & (even_bc == (a & 1))
        if np.any(mask):
            vals = d2[mask].astype(np.float64)
            cnt += vals.size
            inv_d2 = 1.0 / vals
            inv_d6 = inv_d2 * inv_d2 * inv_d2
            s6_sum += float(inv_d6.sum())
            s12_sum += float((inv_d6 * inv_d6).sum())
    pi_up = 355.0 / 113.0
    rm = float(R - 2)
    tail = 2.0 * pi_up * (rm ** (-3) / 3.0 + rm ** (-4) / 2.0 + rm ** (-5) / 5.0)
    eps = 1e-11
    a6_up = s6_sum * (1.0 + eps) + tail
    a12_lo = s12_sum * (1.0 - eps)
    # Wait: E_opt = -A6^2 / (2 A12) where A6 = sum (r^-6), A12 = sum (r^-12)
    # Notice in scaled units (nn = 1, r = |v|/sqrt(2)): A6_nn = 8 * A6_un, A12_nn = 64 * A12_un
    # And -A6_nn^2 / (2 A12_nn) = -(64 A6_un^2) / (128 A12_un) = -A6_un^2 / (2 A12_un)!
    e_lo = -(a6_up * a6_up) / (2.0 * a12_lo)
    return e_lo, 8.0 * a6_up, 64.0 * a12_lo


def check_run11(runs: list[dict]) -> None:
    print("\n=== 3. run11.json INDEPENDENT SUMMARY ===")
    n_tot = len(runs)
    n_ok = sum(1 for r in runs if r.get("status") == "ok")
    bfgs_ok = sum(1 for r in runs if r.get("success", [False, False])[0])
    nm_ok = sum(1 for r in runs if r.get("success", [False, False])[1])
    c_9r = [r for r in runs if abs(r["e"] - (-8.6107798792)) < 1e-5]
    c_fcc = [r for r in runs if abs(r["e"] - (-8.610200157)) < 1e-5]
    other = [r for r in runs if r not in c_9r and r not in c_fcc]
    print(f"  total={n_tot}, status_ok={n_ok}, bfgs_success={bfgs_ok}, nm_success={nm_ok}")
    print(f"  9R cluster: {len(c_9r)} (random={sum(r['tag']=='random' for r in c_9r)}, seed={sum(r['tag']!='random' for r in c_9r)}), min_e={min(r['e'] for r in c_9r):.12f}")
    print(f"  FCC cluster: {len(c_fcc)} (random={sum(r['tag']=='random' for r in c_fcc)}, seed={sum(r['tag']!='random' for r in c_fcc)})")
    print(f"  other ({len(other)}): " + ", ".join(f"(tag={r['tag']}, e={r['e']:.7f}, succ={r['success']})" for r in other))


def main() -> None:
    t0 = time.perf_counter()
    c9r = json.loads(pathlib.Path(sys.argv[1]).read_text(encoding="utf-8"))
    runs = json.loads(pathlib.Path(sys.argv[2]).read_text(encoding="utf-8"))

    check_combinatorics_and_distortion(c9r)

    print("\n=== 2. CERTIFIED ENERGY BOUNDS ===")
    u_rat = upper_9r_bound(c9r, R=40.0, exact_hex=False)
    u_hex = upper_9r_bound(c9r, R=40.0, exact_hex=True)
    e_fcc_lo, a6_nn_up, a12_nn_lo = lower_fcc_bound(R=50)
    print(f"  9r.json upper (R=40, rational approx): E <= {u_rat:.10f}")
    print(f"  9R exact hex upper (R=40, exact sqrt3): E <= {u_hex:.10f}")
    print(f"  FCC lower (R=50, Voronoi tail):        E >= {e_fcc_lo:.10f} (A6_nn<={a6_nn_up:.9f}, A12_nn>={a12_nn_lo:.9f})")
    print(f"  Strict gap (FCC_lo - 9R_hex_up) = {e_fcc_lo - u_hex:.9f} (> 0: {e_fcc_lo > u_hex})")
    print(f"  Heuristic (E_FCC + 2*E_HCP)/3 = {(-8.610200157 + 2*(-8.611070459))/3.0:.9f}")

    check_run11(runs)
    print(f"\nELAPSED: {time.perf_counter() - t0:.2f}s")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
