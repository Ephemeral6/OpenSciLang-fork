#!/usr/bin/env python3
"""Independent verification of ice/20261226-181827-ephemeral6-5432.

Usage: python indep_verify_5432.py <repo-root>
Reads ONLY .xyz coordinate files and logs/greedy-*.json (never runs hflip.py, analyze.py, or water.py).
Independently recomputes exact TIP4P rigid-molecule energies directly from XYZ coordinates,
checks oxygen displacements and seed1-vs-seed2 coordinate diff, and audits all JSON run logs.
Single-threaded numpy, < 2 s runtime, < 20 MB RAM.
"""
from __future__ import annotations

import json
import math
import pathlib
import sys

import numpy as np

COULOMB = 1389.3526
Q_H = 0.52
D_OM = 0.15
LJ_A = 2510400.0
LJ_C = 2552.24


def read_xyz(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lines = path.read_text(encoding="utf-8").splitlines()
    nat = int(lines[0].strip())
    assert nat % 3 == 0
    nmol = nat // 3
    coords = np.array([[float(x) for x in lines[2 + i].split()[1:4]] for i in range(nat)], dtype=np.float64)
    O = coords[0::3]
    H1 = coords[1::3]
    H2 = coords[2::3]
    assert O.shape == (nmol, 3)
    return O, H1, H2


def tip4p_energy(O: np.ndarray, H1: np.ndarray, H2: np.ndarray) -> tuple[float, float, float]:
    """Compute exact TIP4P energy (kJ/mol) and max O-H / H-O-H geometry deviations."""
    v1 = H1 - O
    v2 = H2 - O
    r1 = np.linalg.norm(v1, axis=1)
    r2 = np.linalg.norm(v2, axis=1)
    max_dr = float(max(np.max(np.abs(r1 - 0.9572)), np.max(np.abs(r2 - 0.9572))))
    cos_a = np.sum(v1 * v2, axis=1) / (r1 * r2)
    ang = np.degrees(np.arccos(np.clip(cos_a, -1.0, 1.0)))
    max_da = float(np.max(np.abs(ang - 104.52)))

    bis = v1 / r1[:, None] + v2 / r2[:, None]
    bis /= np.linalg.norm(bis, axis=1, keepdims=True)
    M = O + D_OM * bis

    n = len(O)
    iu, ju = np.triu_indices(n, k=1)
    dO = O[iu] - O[ju]
    R2 = np.sum(dO * dO, axis=1)
    invR2 = 1.0 / R2
    invR6 = invR2 * invR2 * invR2
    e_lj = float(np.sum(LJ_A * invR6 * invR6 - LJ_C * invR6))

    sites = (H1, H2, M)
    charges = (Q_H, Q_H, -2.0 * Q_H)
    e_coul = 0.0
    for sa, qa in zip(sites, charges):
        for sb, qb in zip(sites, charges):
            d = sa[iu] - sb[ju]
            dist = np.sqrt(np.sum(d * d, axis=1))
            e_coul += qa * qb * float(np.sum(1.0 / dist))
    return e_lj + COULOMB * e_coul, max_dr, max_da


def oxy_disp(O_a: np.ndarray, O_b: np.ndarray) -> tuple[float, float]:
    d = np.linalg.norm(O_a - O_b, axis=1)
    return float(np.max(d)), float(np.sqrt(np.mean(d * d)))


def main() -> None:
    root = pathlib.Path(sys.argv[1])
    d5432 = root / "problems/ice/files/20261226-181827-ephemeral6-5432"
    df546 = root / "problems/ice/files/20261226-115759-gavinnull-f546/r2"
    d4ec5 = root / "problems/ice/files/20261226-174410-ephemeral6-4ec5"
    dbase = root / "problems/ice/files/ice-baseline"

    print("=== 1. INDEPENDENT TIP4P ENERGIES DIRECTLY FROM XYZ ===")
    cases = [
        ("start_ice", df546 / "n150-ice-B-s2.xyz", -7406.6114),
        ("start_noice", df546 / "n150-noice-A-s2.xyz", -7423.7498),
        ("ice_s1", d5432 / "tip4p-n150-ice-seed1.xyz", -7410.7673),
        ("ice_s2", d5432 / "tip4p-n150-ice-seed2.xyz", -7410.7673),
        ("ice_s3", d5432 / "tip4p-n150-ice-seed3.xyz", -7409.7449),
        ("noice_s1", d5432 / "tip4p-n150-noice-seed1.xyz", -7423.8908),
        ("noice_s2", d5432 / "tip4p-n150-noice-seed2.xyz", -7425.9298),
        ("noice_s3", d5432 / "tip4p-n150-noice-seed3.xyz", -7425.7681),
        ("4ec5_n160_ice", d4ec5 / "tip4p-n160-ice.xyz", -7940.2468),
        ("4ec5_n140_noice", d4ec5 / "tip4p-n140-noice.xyz", -6909.4127),
        ("ctrl_n12", dbase / "n12.xyz", -492.9082),
        ("ctrl_n20", dbase / "n20.xyz", -872.9887),
    ]
    loaded = {}
    energies = {}
    for name, path, pub in cases:
        O, H1, H2 = read_xyz(path)
        e, max_dr, max_da = tip4p_energy(O, H1, H2)
        diff = e - pub
        assert abs(diff) < 1e-3, f"{name}: {e} vs {pub}"
        loaded[name] = (O, H1, H2)
        energies[name] = e
        print(f"  {name:16s}: E={e:10.4f} (pub {pub:10.4f}, diff={diff:+.5f}), max_dr={max_dr:.2e}, max_da={max_da:.2e}")

    print("\n=== 2. DIFFERENCES & OXYGEN DISPLACEMENTS ===")
    print(f"  start dE (ice - noice) = {energies['start_ice'] - energies['start_noice']:+.4f}")
    for s in (1, 2, 3):
        gi = energies[f"ice_s{s}"] - energies["start_ice"]
        gn = energies[f"noice_s{s}"] - energies["start_noice"]
        dp = energies[f"ice_s{s}"] - energies[f"noice_s{s}"]
        mi, ri = oxy_disp(loaded[f"ice_s{s}"][0], loaded["start_ice"][0])
        mn, rn = oxy_disp(loaded[f"noice_s{s}"][0], loaded["start_noice"][0])
        print(f"  seed {s}: ice_gain={gi:+.4f} (O max={mi:.3f}, rms={ri:.3f}), noice_gain={gn:+.4f} (O max={mn:.3f}, rms={rn:.3f}), pair_dE={dp:+.4f}")
    best_i = min(energies[f"ice_s{s}"] for s in (1, 2, 3))
    best_n = min(energies[f"noice_s{s}"] for s in (1, 2, 3))
    print(f"  best dE (ice - noice) = {best_i - best_n:+.4f}")
    # Max full-atom diff between ice seed1 and seed2
    c1 = np.concatenate(loaded["ice_s1"], axis=1)
    c2 = np.concatenate(loaded["ice_s2"], axis=1)
    print(f"  ice seed1 vs seed2 max coord diff = {float(np.max(np.abs(c1 - c2))):.6f} A")

    print("\n=== 3. RUN LOG AUDIT (logs/greedy-*.json) ===")
    log_dir = d5432 / "logs"
    for p in sorted(log_dir.glob("greedy-*.json")):
        d = json.loads(p.read_text(encoding="utf-8"))
        if isinstance(d, dict) and isinstance(d.get("rounds"), list):
            rds = d["rounds"]
            acc = [r for r in rds if r.get("accepted")]
            print(
                f"  {p.name:34s}: rounds={len(rds):2d}, accepted={len(acc)}, "
                f"E0={d.get('E_start_relaxed'):.4f}, Ef={d.get('E_final'):.4f}"
            )
        elif isinstance(d, dict):
            print(f"  {p.name:28s}: keys={list(d.keys())[:6]}")
    print("ALL CHECKS COMPLETED.")


if __name__ == "__main__":
    main()
