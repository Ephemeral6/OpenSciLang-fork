"""Independent verification script for kelvin-foam/20261226-151138-ephemeral6-1f3a.

Reads the 8 *_flat.json geometry files and curved_runs.jsonl strictly as data
(does NOT import or execute any author code). Independently verifies:
  1. Planar S, per-cell divergence-theorem volumes, max|V/V0 - 1|, cell face
     compositions, and film fan-triangulation triangle counts.
  2. 3-level (S_inf + a/m^2 + b/m^4) and 2-level (h^2) Richardson extrapolations
     from curved_runs.jsonl for all 8 structures.
  3. Reported partial curved differences and Kelvin m=2,4 h^2 extrapolation.
  4. Positive/negative controls (translation invariance, flipped-face volume break).
"""
from collections import Counter, defaultdict
import json
import os
import sys
import numpy as np


def compute_flat_foam(data, flip_first_film=False, shift_all=None):
    L = np.array(data["lattice"], dtype=np.float64)  # rows are lattice vectors
    det_L = abs(float(np.linalg.det(L)))
    n_cells = int(data["cells"])
    V0 = det_L / n_cells
    verts = np.array(data["vertices_xyz"], dtype=np.float64)
    if shift_all is not None:
        verts = verts + np.array(shift_all, dtype=np.float64)

    vols = np.zeros(n_cells, dtype=np.float64)
    total_area = 0.0
    cell_faces = [Counter() for _ in range(n_cells)]
    sum_p = 0

    for idx, film in enumerate(data["films"]):
        c0, c1 = film["cells"]
        sh = np.array(film["shift"], dtype=np.float64)
        fl = film["verts"]
        p = len(fl)
        sum_p += p
        cell_faces[c0][p] += 1
        cell_faces[c1][p] += 1

        pts = np.array([verts[vi] + np.dot(sv, L) for vi, sv in fl], dtype=np.float64)
        # Fan from polygon centroid
        ctr = pts.mean(axis=0)
        area = 0.0
        vol_contrib = 0.0
        for i in range(p):
            a = pts[i]
            b = pts[(i + 1) % p]
            n2 = np.cross(a - ctr, b - ctr)
            area += 0.5 * float(np.linalg.norm(n2))
            vol_contrib += float(np.dot(ctr, n2)) / 6.0
        if flip_first_film and idx == 0:
            vol_contrib = -vol_contrib
        total_area += area
        # c0 gets +vol_contrib; c1 (shifted by +sh relative to c0's reference frame) gets -(vol_contrib - shift_dot_area)
        # Exact shift identity: for any closed shifted copy pts' = pts - sh@L,
        # dot(ctr - sh@L, n2)/6 = dot(ctr, n2)/6 - dot(sh@L, n2)/6
        n2_sum = np.zeros(3, dtype=np.float64)
        for i in range(p):
            n2_sum += np.cross(pts[i] - ctr, pts[(i + 1) % p] - ctr)
        sh_vec = np.dot(sh, L)
        vol_c1 = float(np.dot(ctr - sh_vec, n2_sum)) / 6.0
        if flip_first_film and idx == 0:
            vol_c1 = -vol_c1
        vols[c0] += vol_contrib
        vols[c1] -= vol_c1

    # Orientation sign auto-detection (consistent outward normal sign)
    if vols.sum() < 0:
        vols = -vols

    # Each film is shared by 2 cells, so average surface area per cell is 2 * total_area / n_cells
    S_flat = 2.0 * total_area / (n_cells * (V0 ** (2.0 / 3.0)))
    max_rel_err = float(np.max(np.abs(vols / V0 - 1.0)))
    vol_sum_rel = abs(float(vols.sum()) / det_L - 1.0)
    comp = Counter(tuple(sorted(cf.items())) for cf in cell_faces)
    return S_flat, max_rel_err, vol_sum_rel, dict(comp), sum_p, det_L, vols


def richardson_3level(m_list, s_list):
    """Solve S(m) = S_inf + a/m^2 + b/m^4 from the finest 3 levels."""
    pairs = sorted(zip(m_list, s_list))[-3:]
    A = np.array([[1.0, 1.0 / (m ** 2), 1.0 / (m ** 4)] for m, _ in pairs], dtype=np.float64)
    y = np.array([s for _, s in pairs], dtype=np.float64)
    coeff = np.linalg.solve(A, y)
    return float(coeff[0]), [m for m, _ in pairs]


def richardson_2level(m_list, s_list):
    """Solve S(m) = S_inf + a/m^2 from the finest 2 levels."""
    (m1, s1), (m2, s2) = sorted(zip(m_list, s_list))[-2:]
    r = (m2 / m1) ** 2
    return float((r * s2 - s1) / (r - 1.0)), [m1, m2]


def main():
    flat_dir = sys.argv[1]
    curved_dir = sys.argv[2]
    out_path = sys.argv[3]
    lines = []
    emit = lines.append

    reported_flat = {
        "kelvin": (2, 5.3147397),
        "a15": (8, 5.2969504),
        "sigma": (30, 5.3013264),
        "z": (7, 5.3122467),
        "c15": (24, 5.3279039),
        "c14": (12, 5.3278986),
        "c36": (24, 5.3279011),
        "n56": (76, 5.3023561),
    }
    flat_paths = {
        "kelvin": os.path.join(flat_dir, "kelvin_flat.json"),
        "a15": os.path.join(flat_dir, "a15_flat.json"),
        "sigma": os.path.join(flat_dir, "sigma_flat.json"),
        "z": os.path.join(flat_dir, "z_flat.json"),
        "c15": os.path.join(flat_dir, "c15_flat.json"),
        "c14": os.path.join(curved_dir, "c14_flat.json"),
        "c36": os.path.join(curved_dir, "c36_flat.json"),
        "n56": os.path.join(curved_dir, "n56_flat.json"),
    }

    emit("=== 1. Independent Planar Foam Verification (Divergence Theorem) ===")
    sum_p_map = {}
    for name in ("kelvin", "a15", "sigma", "z", "c15", "c14", "c36", "n56"):
        with open(flat_paths[name], "r", encoding="utf-8") as f:
            data = json.load(f)
        S_flat, max_rel, vsum_rel, comp, sum_p, det_L, vols = compute_flat_foam(data)
        sum_p_map[name] = sum_p
        n_exp, s_exp = reported_flat[name]
        assert data["cells"] == n_exp
        assert abs(round(S_flat, 7) - s_exp) < 1e-12, f"S_flat mismatch for {name}: {S_flat}"
        assert max_rel < 1e-12, f"Volume error too large for {name}: {max_rel}"
        emit(
            f"  {name:7s} n={n_exp:2d} S_flat={S_flat:.7f} (rep {s_exp:.7f}) "
            f"max|V/V0-1|={max_rel:.2e} |sumV/det-1|={vsum_rel:.2e} sum_p={sum_p:4d} comp={comp}"
        )

    # Verify reported triangle counts ntri = m^2 * sum_p
    emit("\n=== 2. Fan-Subdivision Triangle Count Check ===")
    for name, m, rep_ntri in (("kelvin", 2, 288), ("kelvin", 4, 1152), ("a15", 2, 1104), ("sigma", 2, 4128)):
        ntri = (m * m) * sum_p_map[name]
        assert ntri == rep_ntri, f"ntri mismatch for {name} m={m}: {ntri} vs {rep_ntri}"
        emit(f"  {name:7s} m={m}: m^2 * sum_p = {m}^2 * {sum_p_map[name]} = {ntri} (matches {rep_ntri})")

    emit("\n=== 3. Extrapolation Arithmetic Check (from curved_runs.jsonl) ===")
    runs = defaultdict(dict)
    with open(os.path.join(curved_dir, "curved_runs.jsonl"), "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            runs[rec["name"]][rec["m"]] = rec["S"]

    rep_sinf = {
        "a15": 5.2883393,
        "n56": 5.2940010,
        "sigma": 5.2941933,
        "kelvin": 5.3062766,
        "z": 5.3066929,
        "c14": 5.3242036,
        "c36": 5.3242038,
        "c15": 5.3242039,
    }
    max_23_diff = 0.0
    for name, s_exp in sorted(rep_sinf.items(), key=lambda kv: kv[1]):
        ms = sorted(runs[name].keys())
        ss = [runs[name][m] for m in ms]
        s3, m3 = richardson_3level(ms, ss)
        s2, m2 = richardson_2level(ms, ss)
        d23 = abs(s3 - s2)
        if d23 > max_23_diff:
            max_23_diff = d23
        assert abs(round(s3, 7) - s_exp) < 1e-12, f"3-level mismatch for {name}: {s3:.8f} vs {s_exp}"
        emit(
            f"  {name:7s} levels={ms} | 3-lvl({m3})={s3:.7f} (rep {s_exp:.7f}) "
            f"| 2-lvl({m2})={s2:.7f} | |s3-s2|={d23:.2e}"
        )
    assert max_23_diff <= 5e-7 + 1e-10
    emit(f"  Max |3-level - 2-level| across 8 foams = {max_23_diff:.2e} (<= 5e-7: PASS)")

    emit("\n=== 4. Arithmetic on Reported Partial Curved Results ===")
    partial_1f3a = [
        ("kelvin", 2, 5.308741191),
        ("kelvin", 4, 5.306873781),
        ("a15", 2, 5.288843656),
        ("sigma", 2, 5.294638256),
    ]
    for name, m, s_1f3a in partial_1f3a:
        s_orig = runs[name][m]
        diff = s_1f3a - s_orig
        emit(f"  {name:7s} m={m}: 1f3a={s_1f3a:.9f}, orig={s_orig:.9f}, diff={diff:+.3e}")
        assert diff < 0.0
    k_h2, _ = richardson_2level([2, 4], [5.308741191, 5.306873781])
    emit(f"  Kelvin (1f3a) m=2,4 h^2 extrap = {k_h2:.7f} (diff vs orig 5.3062766 = {k_h2 - 5.3062766:+.3e})")
    emit(f"  Gap checks: N56-A15 = {rep_sinf['n56']-rep_sinf['a15']:.7f}, sigma-N56 = {rep_sinf['sigma']-rep_sinf['n56']:.7f}")

    emit("\n=== 5. Positive & Negative Controls (on kelvin_flat.json) ===")
    with open(flat_paths["kelvin"], "r", encoding="utf-8") as f:
        kdata = json.load(f)
    s0, r0, _, _, _, _, _ = compute_flat_foam(kdata)
    s_sh, r_sh, _, _, _, _, _ = compute_flat_foam(kdata, shift_all=[1.23, -4.56, 7.89])
    assert abs(s_sh - s0) < 1e-13 and r_sh < 1e-13
    emit(f"  [POS] Translation invariance shift=(1.23,-4.56,7.89): |dS|={abs(s_sh-s0):.2e}, max|V/V0-1|={r_sh:.2e}")
    _, r_flip, vsum_flip, _, _, _, _ = compute_flat_foam(kdata, flip_first_film=True)
    assert r_flip > 1e-2
    emit(f"  [NEG] Flip first film orientation: max|V/V0-1|={r_flip:.4f} (closure broken as expected)")

    emit("\nALL CHECKS AND CONTROLS PASSED.")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Wrote {len(lines)} lines to {out_path}")


if __name__ == "__main__":
    main()
