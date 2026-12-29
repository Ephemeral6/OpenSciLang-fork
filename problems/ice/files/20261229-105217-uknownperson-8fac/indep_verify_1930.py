#!/usr/bin/env python3
"""Independent single-threaded verification of ice/20261226-131407-gavinnull-1930.

Computes rigid-water LJ sums (P = sum R^-12, S = sum R^-6) and direct Coulomb
sums V(d) (no Chebyshev interpolation) directly from the 50 original XYZ files
in ice-baseline (37) and ice-baseline-tip4p-check (13), plus the 42 relaxed
200-molecule frames in 1930/endpoints.xyz.
"""
import itertools
import math
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import numpy as np

REPO = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
sys.path.insert(0, str(REPO / "problems" / "ice" / "tools"))
import water  # used for CHILL+ ice-core classification & 1-frame energy positive control

OH = 0.9572
HALF_ANGLE = math.radians(104.52) / 2.0
COULOMB = 1389.3526
KB_R = 0.00831446262

# Exact parameter box endpoints
Q_MIN, Q_MAX = 0.52, 0.5897
D_MIN, D_MAX = 0.15, 0.1577
SIG_TIP4P = (2510400.0 / 2552.24) ** (1.0 / 6.0)
EPS_TIP4P = (2552.24 ** 2) / (4.0 * 2510400.0)
SIG_2005, EPS_2005 = 3.1589, 93.2 * KB_R
SIG_ICE, EPS_ICE = 3.1668, 106.1 * KB_R

SIG_MIN, SIG_MAX = SIG_TIP4P, SIG_ICE
EPS_MIN, EPS_MAX = EPS_TIP4P, EPS_ICE

MODELS = {
    "TIP4P": (Q_MIN, D_MIN, SIG_TIP4P, EPS_TIP4P),
    "TIP4P/2005": (0.5564, 0.1546, SIG_2005, EPS_2005),
    "TIP4P/Ice": (Q_MAX, D_MAX, SIG_ICE, EPS_ICE),
}


def read_xyz_all(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    at = 0
    out = []
    while at < len(lines):
        if not lines[at].strip():
            at += 1
            continue
        n = int(lines[at].strip())
        comment = lines[at + 1]
        rows = [ln.split() for ln in lines[at + 2 : at + 2 + n]]
        coords = np.array([[float(r[1]), float(r[2]), float(r[3])] for r in rows], dtype=np.float64)
        out.append((comment, coords.reshape(n // 3, 3, 3)))
        at += 2 + n
    return out


def rigidize(mols: np.ndarray) -> np.ndarray:
    """Re-impose exact rigid OH=0.9572, HOH=104.52 deg keeping O fixed."""
    O = mols[:, 0, :]
    u = mols[:, 1, :] - O
    v = mols[:, 2, :] - O
    u = u / np.linalg.norm(u, axis=1, keepdims=True)
    v = v / np.linalg.norm(v, axis=1, keepdims=True)
    z = u + v
    z = z / np.linalg.norm(z, axis=1, keepdims=True)
    x = u - v
    x = x / np.linalg.norm(x, axis=1, keepdims=True)
    c = OH * math.cos(HALF_ANGLE)
    s = OH * math.sin(HALF_ANGLE)
    out = np.empty_like(mols)
    out[:, 0, :] = O
    out[:, 1, :] = O + c * z + s * x
    out[:, 2, :] = O + c * z - s * x
    return out


def frame_terms(mols: np.ndarray):
    """Compute exact O-O LJ invariants (P, S) and unit-bisector z for direct V(d)."""
    O = mols[:, 0, :]
    n = O.shape[0]
    diff = O[:, None, :] - O[None, :, :]
    iu, ju = np.triu_indices(n, k=1)
    r2 = np.sum(diff[iu, ju] ** 2, axis=1)
    r6 = 1.0 / (r2 * r2 * r2)
    S = float(np.sum(r6))
    P = float(np.sum(r6 * r6))
    b = mols[:, 1, :] + mols[:, 2, :] - 2.0 * O
    z = b / np.linalg.norm(b, axis=1, keepdims=True)
    return P, S, O, mols[:, 1, :], mols[:, 2, :], z


def direct_V(O, H1, H2, z, d: float) -> float:
    """Exact direct Coulomb energy V(d) for q_H=+1, q_M=-2 in kJ/mol/e^2."""
    M = O + d * z
    n = O.shape[0]
    pts = np.stack([H1, H2, M], axis=1)  # (n, 3, 3)
    charges = np.array([1.0, 1.0, -2.0], dtype=np.float64)
    total = 0.0
    for a in range(3):
        pa = pts[:, a, :]
        qa = charges[a]
        for b in range(3):
            pb = pts[:, b, :]
            qb = charges[b]
            iu, ju = np.triu_indices(n, k=1)
            dr = pa[iu] - pb[ju]
            inv_r = 1.0 / np.sqrt(np.sum(dr * dr, axis=1))
            if a == b:
                total += qa * qb * float(np.sum(inv_r))
            else:
                total += qa * qb * float(np.sum(inv_r))  # (b,a) loop covers the opposite triangle
    return COULOMB * total


def eval_energy(P, S, V_val, q, sig, eps):
    return 4.0 * eps * ((sig ** 12) * P - (sig ** 6) * S) + (q * q) * V_val


def main():
    t0 = time.perf_counter()
    print(f"Box: q=[{Q_MIN}, {Q_MAX}], d=[{D_MIN}, {D_MAX}], "
          f"sig=[{SIG_MIN:.6f}, {SIG_MAX:.6f}], eps=[{EPS_MIN:.6f}, {EPS_MAX:.6f}]")

    # 1. Load 37 files from ice-baseline + 13 from ice-baseline-tip4p-check
    bdir = REPO / "problems" / "ice" / "files" / "ice-baseline"
    cdir = REPO / "problems" / "ice" / "files" / "ice-baseline-tip4p-check"
    base_names = []
    for m in ("tip4p", "tip4p-2005", "tip4p-ice"):
        for n in (90, 123, 150, 175, 200, 293):
            base_names.append(f"{m}-n{n}.xyz")
            base_names.append(f"{m}-n{n}-ice.xyz")
    base_names.append("tip4p-n90-earlier.xyz")
    chk_names = sorted(p.name for p in cdir.glob("*.xyz"))

    print(f"Loaded file counts: ice-baseline={len(base_names)}, tip4p-check={len(chk_names)}, total={len(base_names)+len(chk_names)}")

    frames = []
    V_cache = {}
    for src, dpath, names in [("B", bdir, base_names), ("C", cdir, chk_names)]:
        for nm in names:
            _, mols_raw = read_xyz_all(dpath / nm)[0]
            mols = rigidize(mols_raw)
            n = mols.shape[0]
            # Classify via water.ice (CHILL+)
            _, core_list = water.ice([m.tolist() for m in mols])
            core = len(core_list)
            is_ice = core >= 10
            P, S, O, H1, H2, z = frame_terms(mols)
            key = f"{src}:{nm[:-4]}"
            # Direct V(d) only at the two endpoint d values + TIP4P/2005 d=0.1546
            vd = {
                D_MIN: direct_V(O, H1, H2, z, D_MIN),
                0.1546: direct_V(O, H1, H2, z, 0.1546),
                D_MAX: direct_V(O, H1, H2, z, D_MAX),
            }
            frames.append({
                "key": key, "n": n, "core": core, "ice": is_ice,
                "P": P, "S": S, "vd": vd, "mols": mols,
            })

    # Positive control vs water.energy on 3 frames
    for key, mod in [("B:tip4p-n90", "tip4p"), ("B:tip4p-2005-n90-ice", "tip4p-2005"), ("B:tip4p-ice-n123", "tip4p-ice")]:
        fx = next(f for f in frames if f["key"] == key)
        qm, dm, sm, em = MODELS[mod.upper().replace("TIP4P-2005", "TIP4P/2005").replace("TIP4P-ICE", "TIP4P/Ice")]
        e_ours = eval_energy(fx["P"], fx["S"], fx["vd"][dm], qm, sm, em)
        e_ref = water.energy([m.tolist() for m in fx["mols"]], mod)
        print(f"[Pos ctrl] {key} ({mod}): ours={e_ours:.9f}, water.energy={e_ref:.9f}, diff={abs(e_ours-e_ref):.3e} kJ/mol")

    # Frame counts per N
    by_n = {}
    for f in frames:
        by_n.setdefault(f["n"], []).append(f)
    print("Frame counts per N:", {n: (len(by_n[n]), sum(f["ice"] for f in by_n[n]), sum(not f["ice"] for f in by_n[n])) for n in sorted(by_n)})

    # 2. Three models & 16-corner box extrema (exact direct sum!)
    print("\n=== [1] Three-model gaps G = min(ice) - min(no-ice) & 16-corner extrema (kJ/mol) ===")
    corners = list(itertools.product((Q_MIN, Q_MAX), (D_MIN, D_MAX), (SIG_MIN, SIG_MAX), (EPS_MIN, EPS_MAX)))
    for n in sorted(by_n):
        ice_f = [f for f in by_n[n] if f["ice"]]
        noi_f = [f for f in by_n[n] if not f["ice"]]
        mvals = {}
        for mname, (q, d, sig, eps) in MODELS.items():
            ei = min(eval_energy(f["P"], f["S"], f["vd"][d], q, sig, eps) for f in ice_f)
            eo = min(eval_energy(f["P"], f["S"], f["vd"][d], q, sig, eps) for f in noi_f)
            mvals[mname] = ei - eo
        cvals = []
        for q, d, sig, eps in corners:
            ei = min(eval_energy(f["P"], f["S"], f["vd"][d], q, sig, eps) for f in ice_f)
            eo = min(eval_energy(f["P"], f["S"], f["vd"][d], q, sig, eps) for f in noi_f)
            cvals.append((ei - eo, (q, d, sig, eps)))
        if n <= 150:
            ext, pos = min(cvals, key=lambda x: x[0])
            kind = "min"
        else:
            ext, pos = max(cvals, key=lambda x: x[0])
            kind = "max"
        print(f"N={n:3d}: TIP4P={mvals['TIP4P']:+9.3f}  2005={mvals['TIP4P/2005']:+9.3f}  Ice={mvals['TIP4P/Ice']:+9.3f}  "
              f"corner {kind}={ext:+10.5f} at (q={pos[0]}, d={pos[1]}, s={pos[2]:.4f}, e={pos[3]:.4f})")

    # 3. Intra-class swap & single-pair flips
    print("\n=== [2] Intra-class swap & single-pair flips ===")
    f175_i = [f for f in by_n[175] if f["ice"]]
    f175_o = [f for f in by_n[175] if not f["ice"]]
    for q in (0.52, 0.5897):
        best_i = min(f175_i, key=lambda f: eval_energy(f["P"], f["S"], f["vd"][D_MIN], q, SIG_TIP4P, EPS_TIP4P))
        best_o = min(f175_o, key=lambda f: eval_energy(f["P"], f["S"], f["vd"][D_MIN], q, SIG_TIP4P, EPS_TIP4P))
        gi = eval_energy(best_i["P"], best_i["S"], best_i["vd"][D_MIN], q, SIG_TIP4P, EPS_TIP4P)
        go = eval_energy(best_o["P"], best_o["S"], best_o["vd"][D_MIN], q, SIG_TIP4P, EPS_TIP4P)
        print(f"175 @ TIP4P(d,s,e), q={q}: G={gi-go:+.3f}, ice={best_i['key']}, no-ice={best_o['key']}")

    p150_i = next(f for f in frames if f["key"] == "B:tip4p-n150-ice")
    p150_o = next(f for f in frames if f["key"] == "B:tip4p-n150")
    for q in (0.52, 0.5897):
        g = eval_energy(p150_i["P"], p150_i["S"], p150_i["vd"][D_MIN], q, SIG_TIP4P, EPS_TIP4P) - \
            eval_energy(p150_o["P"], p150_o["S"], p150_o["vd"][D_MIN], q, SIG_TIP4P, EPS_TIP4P)
        print(f"150 TIP4P pair @ TIP4P(d,s,e), q={q}: G={g:+.3f}")
    p150_i2 = next(f for f in frames if f["key"] == "C:tip4p-n150-ice-from-tip4p-ice")
    p150_o2 = next(f for f in frames if f["key"] == "C:tip4p-n150-from-tip4p-ice")
    g4 = min(eval_energy(f["P"], f["S"], f["vd"][D_MIN], 0.5897, SIG_TIP4P, EPS_TIP4P) for f in (p150_i, p150_i2)) - \
         min(eval_energy(f["P"], f["S"], f["vd"][D_MIN], 0.5897, SIG_TIP4P, EPS_TIP4P) for f in (p150_o, p150_o2))
    print(f"150 4-frame pool @ TIP4P(d,s,e), q=0.5897: G={g4:+.3f}")

    for label, ki, ko in [
        ("C:tip4p-ice-n175-from-tip4p pair", "C:tip4p-ice-n175-ice-from-tip4p", "C:tip4p-ice-n175-from-tip4p"),
        ("B:tip4p-n175 pair", "B:tip4p-n175-ice", "B:tip4p-n175"),
    ]:
        p_i = next(f for f in frames if f["key"] == ki)
        p_o = next(f for f in frames if f["key"] == ko)
        g_flip = eval_energy(p_i["P"], p_i["S"], p_i["vd"][D_MAX], 0.52, SIG_ICE, EPS_ICE) - \
                 eval_energy(p_o["P"], p_o["S"], p_o["vd"][D_MAX], 0.52, SIG_ICE, EPS_ICE)
        print(f"175 {label} @ TIP4P/Ice(d,s,e), q=0.52: G={g_flip:+.3f}")

    # 4. Critical charge at corner (d_max, sig_max, eps_max) for N=200 (direct sum!)
    print("\n=== [3] Critical charge for N=200 at (d_max, sig_max, eps_max) ===")
    f200_i = [f for f in by_n[200] if f["ice"]]
    f200_o = [f for f in by_n[200] if not f["ice"]]
    bi = min(f200_i, key=lambda f: eval_energy(f["P"], f["S"], f["vd"][D_MAX], Q_MIN, SIG_MAX, EPS_MAX))
    bo = min(f200_o, key=lambda f: eval_energy(f["P"], f["S"], f["vd"][D_MAX], Q_MIN, SIG_MAX, EPS_MAX))
    rep_d = 4.0 * EPS_MAX * (SIG_MAX ** 12) * (bi["P"] - bo["P"])
    disp_d = -4.0 * EPS_MAX * (SIG_MAX ** 6) * (bi["S"] - bo["S"])
    elec_c = bi["vd"][D_MAX] - bo["vd"][D_MAX]
    q_star = math.sqrt(-(rep_d + disp_d) / elec_c)
    print(f"Best pair: ice={bi['key']}, no-ice={bo['key']}")
    print(f"rep={rep_d:+.6f}, disp={disp_d:+.6f}, elec_coeff={elec_c:+.6f}")
    print(f"q* (direct sum) = {q_star:.14f} (vs 1930: 0.51877064686688, diff={abs(q_star-0.51877064686688):.3e})")
    for q_test in (0.51877065, 0.51877064, 0.518):
        g200 = (rep_d + disp_d) + elec_c * q_test * q_test
        print(f"  q={q_test}: G_200={g200:+.6e}")
    # Check 175 and 293 at q=0.518, Ice(d,s,e)
    for n in (175, 293):
        ei = min(eval_energy(f["P"], f["S"], f["vd"][D_MAX], 0.518, SIG_MAX, EPS_MAX) for f in by_n[n] if f["ice"])
        eo = min(eval_energy(f["P"], f["S"], f["vd"][D_MAX], 0.518, SIG_MAX, EPS_MAX) for f in by_n[n] if not f["ice"])
        print(f"  q=0.518 Ice(d,s,e): G_{n}={ei-eo:+.4f}")

    # 5. Endpoints.xyz (42 relaxed 200-molecule frames) & 52-frame critical charge
    print("\n=== [4] Relaxed 200-molecule endpoints.xyz (42 frames) ===")
    ep_path = REPO / "problems" / "ice" / "files" / "20261226-131407-gavinnull-1930" / "endpoints.xyz"
    eps_raw = read_xyz_all(ep_path)
    print(f"endpoints.xyz frame count: {len(eps_raw)}")
    by_q = {}
    for comment, mols_raw in eps_raw:
        toks = dict(t.split("=", 1) for t in comment.split() if "=" in t)
        q = float(toks["q"])
        core = int(toks["core"])
        e_hdr = float(toks["E"])
        mols = rigidize(mols_raw)
        P, S, O, H1, H2, z = frame_terms(mols)
        v_ice = direct_V(O, H1, H2, z, D_MAX)
        e_val = eval_energy(P, S, v_ice, q, SIG_MAX, EPS_MAX)
        by_q.setdefault(q, []).append({"core": core, "E": e_val, "E_hdr": e_hdr, "P": P, "S": S, "vd": v_ice, "mols": mols})

    max_hdr_diff = 0.0
    for q in sorted(by_q, reverse=True):
        grp = by_q[q]
        for g in grp:
            max_hdr_diff = max(max_hdr_diff, abs(g["E"] - g["E_hdr"]))
        ei = [g["E"] for g in grp if g["core"] >= 10]
        eo = [g["E"] for g in grp if g["core"] < 10]
        sp_i = max(ei) - min(ei)
        sp_o = max(eo) - min(eo)
        gap_rel = min(ei) - min(eo)
        gap_fix = (rep_d + disp_d) + elec_c * q * q
        print(f"  q={q:.5f}: n_ice={len(ei)}, n_noi={len(eo)}, spread=({sp_i:.2e}, {sp_o:.2e}), G_rel={gap_rel:+.6f}, G_fix={gap_fix:+.6f}")
    print(f"Max |E_recomputed - E_header| across 42 endpoints: {max_hdr_diff:.3e} kJ/mol")

    # 52-frame pool adding lowest q=0.518 ice & no-ice endpoints
    g518 = by_q[0.518]
    r_i = min((g for g in g518 if g["core"] >= 10), key=lambda g: g["E"])
    r_o = min((g for g in g518 if g["core"] < 10), key=lambda g: g["E"])
    # Check 52-frame corner critical charge
    rep52 = 4.0 * EPS_MAX * (SIG_MAX ** 12) * (r_i["P"] - r_o["P"])
    disp52 = -4.0 * EPS_MAX * (SIG_MAX ** 6) * (r_i["S"] - r_o["S"])
    ec52 = r_i["vd"] - r_o["vd"]
    q52 = math.sqrt(-(rep52 + disp52) / ec52)
    print(f"52-frame corner q* = {q52:.10f} (vs 1930: 0.5138017080)")
    print(f"52-frame @ q=0.5138: G = {(rep52+disp52)+ec52*0.5138**2:+.5f}")
    # Original box max (q=0.52) with 52 frames
    all_i = f200_i + [{"P": r_i["P"], "S": r_i["S"], "vd": {D_MAX: r_i["vd"]}}]
    all_o = f200_o + [{"P": r_o["P"], "S": r_o["S"], "vd": {D_MAX: r_o["vd"]}}]
    g52_052 = min(eval_energy(f["P"], f["S"], f["vd"][D_MAX], Q_MIN, SIG_MAX, EPS_MAX) for f in all_i) - \
              min(eval_energy(f["P"], f["S"], f["vd"][D_MAX], Q_MIN, SIG_MAX, EPS_MAX) for f in all_o)
    print(f"52-frame @ q=0.5200 Ice(d,s,e): G = {g52_052:+.4f}")

    # 6. Oxygen-skeleton uniform expansion control on ALL 7 n=200 frames about centroid (q=0.518, TIP4P/Ice d,s,e)
    print("\n=== [5] Oxygen-skeleton expansion control (all 7 n=200 frames, centroid-centered, q=0.518, TIP4P/Ice d,s,e) ===")
    for frac in (0.003, 0.004, 0.025):
        s = 1.0 + frac
        exp_ice, exp_noi = [], []
        for f in by_n[200]:
            m = f["mols"].copy()
            O = m[:, 0, :]
            shift = (O - O.mean(axis=0)) * (s - 1.0)
            m = m + shift[:, None, :]
            _, core_list = water.ice([mol.tolist() for mol in m])
            core = len(core_list)
            P, S, O2, H1, H2, z = frame_terms(m)
            vd = direct_V(O2, H1, H2, z, D_MAX)
            rep = 4.0 * EPS_MAX * (SIG_MAX ** 12) * P
            disp = -4.0 * EPS_MAX * (SIG_MAX ** 6) * S
            elec = (0.518 ** 2) * vd
            rec = (rep + disp + elec, rep, disp, elec, core, f["key"])
            (exp_ice if core >= 10 else exp_noi).append(rec)
        bi_e = min(exp_ice, key=lambda x: x[0])
        bo_e = min(exp_noi, key=lambda x: x[0])
        print(f"  x{s:.3f}: G={bi_e[0]-bo_e[0]:+.4f}  rep={bi_e[1]-bo_e[1]:+.3f}  disp={bi_e[2]-bo_e[2]:+.3f}  "
              f"elec={bi_e[3]-bo_e[3]:+.3f}  cores={bi_e[4]}/{bo_e[4]} ({bi_e[5]}|{bo_e[5]})")

    print(f"\nElapsed: {time.perf_counter() - t0:.2f} s")


if __name__ == "__main__":
    main()
