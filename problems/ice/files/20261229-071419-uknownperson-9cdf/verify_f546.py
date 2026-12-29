#!/usr/bin/env python3
"""Independent pure-NumPy verification of OpenSciLang record 20261226-115759-gavinnull-f546.

Does NOT import or run water.py, recheck.py, analyze.py, or any author script.
Implements rigid TIP4P / TIP4P/2005 / TIP4P/Ice energy, analytical rigid-body gradient,
hydrogen-bond counting, connectivity/geometry checks, and CHILL+ ice-core classification
(both `core4` and `strict` conventions) directly from the literature definitions.

Usage (from repository root):
    python problems/ice/files/20261229-071419-uknownperson-9cdf/verify_f546.py
"""
import math
import re
from pathlib import Path
import numpy as np

# Rigid water geometry and electrostatic constants (kJ/mol, A, e)
OH_LEN = 0.9572
HOH_RAD = math.radians(104.52)
K_COULOMB_TOPIC = 1389.3526       # matches CCD/topic convention
K_COULOMB_CODATA = 1389.3545764   # CODATA 2018 exact value
R_GAS_KJ = 0.00831446262
NEAR_CUTOFF = 3.5
CONN_CUTOFF = 4.0
MIN_OO_VALID = 2.3
MAX_SHIFT_VALID = 0.01
CORE_THRESH = 10
HB_COS_LIMIT = -math.cos(math.radians(30.0))  # O-H...O > 150 deg


def _lj_from_eps_sigma(q, d, eps_over_k, sigma):
    four_eps = 4.0 * eps_over_k * R_GAS_KJ
    return q, d, four_eps * sigma**12, four_eps * sigma**6


# Jorgensen et al. (1983), Abascal & Vega (2005), Abascal et al. (2005)
MODELS = {
    "tip4p": (0.52, 0.15, 600e3 * 4.184, 610.0 * 4.184),
    "tip4p-2005": _lj_from_eps_sigma(0.5564, 0.1546, 93.2, 3.1589),
    "tip4p-ice": _lj_from_eps_sigma(0.5897, 0.1577, 106.1, 3.1668),
}


def read_xyz(path: Path):
    lines = path.read_text(encoding="utf-8").splitlines()
    nat = int(lines[0].strip())
    comment = lines[1].strip()
    model = "tip4p"
    for tok in comment.split():
        if tok.startswith("model="):
            model = tok[6:]
    coords = np.empty((nat, 3), dtype=np.float64)
    labels = []
    for k in range(nat):
        parts = lines[2 + k].split()
        labels.append(parts[0])
        coords[k, 0] = float(parts[1])
        coords[k, 1] = float(parts[2])
        coords[k, 2] = float(parts[3])
    assert nat % 3 == 0 and labels == ["O", "H", "H"] * (nat // 3), f"Bad XYZ {path}"
    assert np.all(np.isfinite(coords)), f"Non-finite coords in {path}"
    return model, comment, coords.reshape(-1, 3, 3)


def rigidify(mols: np.ndarray):
    o = mols[:, 0, :]
    u = mols[:, 1, :] - o
    v = mols[:, 2, :] - o
    u = u / np.linalg.norm(u, axis=1, keepdims=True)
    v = v / np.linalg.norm(v, axis=1, keepdims=True)
    z = u + v
    z = z / np.linalg.norm(z, axis=1, keepdims=True)
    x = u - v
    x = x / np.linalg.norm(x, axis=1, keepdims=True)
    c = OH_LEN * math.cos(HOH_RAD / 2.0)
    s = OH_LEN * math.sin(HOH_RAD / 2.0)
    new = np.empty_like(mols)
    new[:, 0, :] = o
    new[:, 1, :] = o + c * z + s * x
    new[:, 2, :] = o + c * z - s * x
    max_shift = float(np.linalg.norm(new - mols, axis=2).max())
    return new, max_shift


def energy_and_grad(mols: np.ndarray, model: str, k_coul: float = K_COULOMB_TOPIC):
    q, d_om, a12, c6 = MODELS[model]
    n = mols.shape[0]
    o = mols[:, 0, :]
    h1 = mols[:, 1, :]
    h2 = mols[:, 2, :]
    bis = h1 + h2 - 2.0 * o
    bis = bis / np.linalg.norm(bis, axis=1, keepdims=True)
    m_site = o + d_om * bis

    # Sites: (n, 3, 3) -> H1, H2, M
    sites = np.stack([h1, h2, m_site], axis=1)
    charges = np.array([q, q, -2.0 * q], dtype=np.float64)

    # O-O LJ
    d_oo = o[:, None, :] - o[None, :, :]  # (n, n, 3)
    r2_oo = np.sum(d_oo * d_oo, axis=2)
    np.fill_diagonal(r2_oo, np.inf)
    iu = np.triu_indices(n, k=1)
    min_oo = float(np.sqrt(r2_oo[iu].min())) if n > 1 else math.inf

    inv_r2_oo = 1.0 / r2_oo
    inv_r6_oo = inv_r2_oo**3
    inv_r12_oo = inv_r6_oo * inv_r6_oo
    e_lj = 0.5 * float(np.sum(a12 * inv_r12_oo - c6 * inv_r6_oo))
    f_oo_coeff = (12.0 * a12 * inv_r12_oo - 6.0 * c6 * inv_r6_oo) * inv_r2_oo
    f_o = np.sum(f_oo_coeff[:, :, None] * d_oo, axis=1)

    # Site-site Coulomb (vectorized over 3x3 site pairs to keep RAM tiny)
    e_coul = 0.0
    f_sites = np.zeros_like(sites)
    for a in range(3):
        pa = sites[:, a, :]
        qa = charges[a]
        for b in range(3):
            pb = sites[:, b, :]
            qb = charges[b]
            d_ab = pa[:, None, :] - pb[None, :, :]
            r2 = np.sum(d_ab * d_ab, axis=2)
            np.fill_diagonal(r2, np.inf)
            inv_r = 1.0 / np.sqrt(r2)
            e_pair = k_coul * qa * qb * inv_r
            e_coul += 0.5 * float(np.sum(e_pair))
            coeff = e_pair * (inv_r * inv_r)
            f_sites[:, a, :] += np.sum(coeff[:, :, None] * d_ab, axis=1)

    f_tot = f_o + np.sum(f_sites, axis=1)
    rel = sites - o[:, None, :]
    torque = np.sum(np.cross(rel, f_sites), axis=1)
    max_grad = float(max(np.abs(f_tot).max(), np.abs(torque).max()))
    return e_lj + e_coul, max_grad, min_oo, r2_oo


def is_connected(r2_oo: np.ndarray, cutoff: float = CONN_CUTOFF) -> bool:
    n = r2_oo.shape[0]
    cut2 = cutoff * cutoff
    adj = r2_oo < cut2
    seen = np.zeros(n, dtype=bool)
    seen[0] = True
    stack = [0]
    while stack:
        i = stack.pop()
        for j in np.flatnonzero(adj[i]):
            if not seen[j]:
                seen[j] = True
                stack.append(int(j))
    return bool(seen.all())


def count_hbonds(mols: np.ndarray, r2_oo: np.ndarray) -> int:
    o = mols[:, 0, :]
    near = r2_oo < (NEAR_CUTOFF * NEAR_CUTOFF)
    total = 0
    for h_idx in (1, 2):
        h = mols[:, h_idx, :]
        oh = o - h
        oh_u = oh / np.linalg.norm(oh, axis=1, keepdims=True)
        # vector from h_i to o_j
        i_idx, j_idx = np.nonzero(near)
        vec = o[j_idx] - h[i_idx]
        vec_u = vec / np.linalg.norm(vec, axis=1, keepdims=True)
        dots = np.sum(oh_u[i_idx] * vec_u, axis=1)
        total += int(np.sum(dots < HB_COS_LIMIT))
    return total


def _p3(x: np.ndarray) -> np.ndarray:
    return 0.5 * (5.0 * x * x * x - 3.0 * x)


def _chill_corr_p3(u: np.ndarray, v: np.ndarray) -> float:
    dot_uv = u @ v.T
    dot_uu = u @ u.T
    dot_vv = v @ v.T
    num = float(np.sum(_p3(dot_uv)))
    den = float(np.sum(_p3(dot_uu)) * np.sum(_p3(dot_vv)))
    return num / math.sqrt(den) if den > 1e-12 else 0.0


def _chill_corr_y3m(u: np.ndarray, v: np.ndarray) -> float:
    """Explicit spherical harmonics Y_{3m} (m=-3..3) cross-check (without scipy)."""
    def q3_vec(dirs: np.ndarray):
        x, y, z = dirs[:, 0], dirs[:, 1], dirs[:, 2]
        r2 = x * x + y * y + z * z
        # Unnormalized solid harmonics proportional to Y_{3m} with exact Condon-Shortley weights
        # Using sqrt((4pi/7) * sum |Y_{3m}|^2) invariance -> exact match to P_3(u.v)
        c30 = math.sqrt(7.0 / (16.0 * math.pi))
        c31 = math.sqrt(21.0 / (64.0 * math.pi))
        c32 = math.sqrt(105.0 / (32.0 * math.pi))
        c33 = math.sqrt(35.0 / (64.0 * math.pi))
        s = x + 1j * y
        s_conj = x - 1j * y
        y0 = c30 * (5.0 * z**3 - 3.0 * z * r2)
        y1 = -c31 * s * (5.0 * z**2 - r2)
        ym1 = -np.conj(y1)
        y2 = c32 * z * (s**2)
        ym2 = np.conj(y2)
        y3 = -c33 * (s**3)
        ym3 = -np.conj(y3)
        vec = np.array([np.sum(w) for w in (ym3, ym2, ym1, y0, y1, y2, y3)], dtype=np.complex128)
        return vec

    qi = q3_vec(u)
    qj = q3_vec(v)
    num = float(np.real(np.vdot(qi, qj)))
    den = float(np.real(np.vdot(qi, qi)) * np.real(np.vdot(qj, qj)))
    return num / math.sqrt(den) if den > 1e-12 else 0.0


def chill_plus(mols: np.ndarray, r2_oo: np.ndarray, strict: bool = False):
    o = mols[:, 0, :]
    n = o.shape[0]
    cut2 = NEAR_CUTOFF * NEAR_CUTOFF
    near = []
    for i in range(n):
        js = np.flatnonzero(r2_oo[i] < cut2)
        if not strict:
            order = np.argsort(r2_oo[i, js])
            js = js[order[:4]]
        near.append([int(j) for j in js])

    ways = []
    for i in range(n):
        if len(near[i]) == 0:
            ways.append(np.zeros((0, 3)))
        else:
            d = o[near[i]] - o[i]
            ways.append(d / np.linalg.norm(d, axis=1, keepdims=True))

    kind = [""] * n
    for i in range(n):
        if len(near[i]) != 4:
            continue
        stag = 0
        ecl = 0
        for j in near[i]:
            c = _chill_corr_p3(ways[i], ways[j])
            if c <= -0.8:
                stag += 1
            elif -0.35 <= c <= 0.25:
                ecl += 1
        if stag == 4:
            kind[i] = "Ic"
        elif stag == 3 and ecl == 1:
            kind[i] = "Ih"

    # Build undirected adjacency among classified molecules
    near_sets = [set(js) for js in near]
    best = []
    seen = set()
    for i in range(n):
        if not kind[i] or i in seen:
            continue
        comp = []
        todo = [i]
        seen.add(i)
        while todo:
            a = todo.pop()
            comp.append(a)
            for b in range(n):
                if kind[b] and b not in seen and (b in near_sets[a] or a in near_sets[b]):
                    seen.add(b)
                    todo.append(b)
        if len(comp) > len(best):
            best = comp
    return kind.count("Ih"), kind.count("Ic"), len(best), near, ways


def parse_water_check(path: Path):
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("  "):
            continue
        fname, rest = line.split(": ", 1)
        m = re.search(
            r"^(tip4p(?:-2005|-ice)?)\s+n\s*=\s*(\d+)\s+E\s*=\s*([-\d.]+)\s+kJ/mol.*"
            r"hydrogen bonds\s+(\d+)\s+Ih\s+(\d+)\s+Ic\s+(\d+)\s+largest group\s+(\d+)",
            rest,
        )
        assert m, f"Could not parse line: {line}"
        key = Path(fname).name if "r2/" not in fname else "r2/" + Path(fname).name
        out[key] = dict(
            model=m.group(1),
            n=int(m.group(2)),
            E=float(m.group(3)),
            hb=int(m.group(4)),
            Ih=int(m.group(5)),
            Ic=int(m.group(6)),
            core4=int(m.group(7)),
        )
    return out


def parse_analysis_txt(path: Path):
    rows = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(
            r"^(\d+)\s+(r[12])\s+(ice|noice)\s+(-|[ABCD])\s+E=([-\d.]+)\s+core4=(\d+)\s+strict=(\d+)\s+force=([\deE.+-]+)\s+(\S+)$",
            line.strip(),
        )
        if m:
            rows[m.group(9)] = dict(
                n=int(m.group(1)),
                run=m.group(2),
                search=m.group(3),
                chain=m.group(4),
                E=float(m.group(5)),
                core4=int(m.group(6)),
                strict=int(m.group(7)),
                force=float(m.group(8)),
            )
    return rows


def main():
    base = Path("problems/ice/files/20261226-115759-gavinnull-f546")
    print("=== 1. Mathematical & Positive Controls ===")
    # Check P3 vs explicit Y_{3m} on ice-baseline n20
    n20_model, _, n20_raw = read_xyz(Path("problems/ice/files/ice-baseline/n20.xyz"))
    n20, _ = rigidify(n20_raw)
    e20, g20, oo20, r2_20 = energy_and_grad(n20, "tip4p", K_COULOMB_TOPIC)
    e20_c, _, _, _ = energy_and_grad(n20, "tip4p", K_COULOMB_CODATA)
    _, _, _, near20, ways20 = chill_plus(n20, r2_20, strict=False)
    max_y3m_diff = 0.0
    for i in range(len(n20)):
        for j in near20[i]:
            if len(near20[i]) >= 1 and len(near20[j]) >= 1:
                max_y3m_diff = max(max_y3m_diff, abs(_chill_corr_p3(ways20[i], ways20[j]) - _chill_corr_y3m(ways20[i], ways20[j])))
    print(f"CHILL+ P3 vs explicit Y3m max |diff| on n20: {max_y3m_diff:.3e}")

    for cname in ("n6.xyz", "n12.xyz", "n20.xyz"):
        p = Path("problems/ice/files/ice-baseline") / cname
        m, _, raw = read_xyz(p)
        mols, sh = rigidify(raw)
        e_t, g, oo, _ = energy_and_grad(mols, m, K_COULOMB_TOPIC)
        e_c, _, _, _ = energy_and_grad(mols, m, K_COULOMB_CODATA)
        print(f"Control {cname:7s}: model={m:5s} E(topic)={e_t:.5f} E(CODATA)={e_c:.5f} max_grad={g:.2e} max_shift={sh:.2e} min_OO={oo:.3f}")

    # Baseline 150 reference from ice-baseline-tip4p-check
    for cname in ("tip4p-n150-from-tip4p-ice.xyz", "tip4p-n150-ice-from-tip4p-ice.xyz"):
        p = Path("problems/ice/files/ice-baseline-tip4p-check") / cname
        m, _, raw = read_xyz(p)
        mols, sh = rigidify(raw)
        e_t, g, _, r2 = energy_and_grad(mols, m, K_COULOMB_TOPIC)
        _, _, c4, _, _ = chill_plus(mols, r2, strict=False)
        print(f"Prior150 {cname}: E={e_t:.4f} core4={c4} max_grad={g:.2e}")

    print("\n=== 2. Independent Re-evaluation of ALL 69 Attached Structures ===")
    wc1 = parse_water_check(base / "water-check.txt")
    wc2 = parse_water_check(base / "water-check-r2.txt")
    wc_all = {**wc1, **wc2}
    an_ref = parse_analysis_txt(base / "analysis.txt")

    r1_files = sorted(base.glob("tip4p-*.xyz"))
    r2_files = sorted((base / "r2").glob("n*-s2.xyz"))
    all_files = r1_files + r2_files
    print(f"Total XYZ files found: {len(all_files)} (r1+other-models={len(r1_files)}, r2={len(r2_files)})")

    max_e_diff = 0.0
    max_codata_diff = 0.0
    max_grad_all = 0.0
    max_shift_all = 0.0
    min_oo_all = math.inf
    mismatches = []
    tip4p_rows = []
    other_model_E = {}

    for p in all_files:
        rel = p.relative_to(base).as_posix()
        model, comment, raw = read_xyz(p)
        mols, shift = rigidify(raw)
        e_t, grad, min_oo, r2 = energy_and_grad(mols, model, K_COULOMB_TOPIC)
        e_c, _, _, _ = energy_and_grad(mols, model, K_COULOMB_CODATA)
        conn = is_connected(r2, CONN_CUTOFF)
        hb = count_hbonds(mols, r2)
        ih, ic, core4, _, _ = chill_plus(mols, r2, strict=False)
        _, _, strict_c, _, _ = chill_plus(mols, r2, strict=True)

        max_grad_all = max(max_grad_all, grad)
        max_shift_all = max(max_shift_all, shift)
        min_oo_all = min(min_oo_all, min_oo)
        max_codata_diff = max(max_codata_diff, abs(e_c - e_t))

        valid = (shift <= MAX_SHIFT_VALID) and (min_oo >= MIN_OO_VALID) and conn
        if not valid:
            mismatches.append(f"INVALID: {rel} shift={shift} min_oo={min_oo} conn={conn}")

        ref = wc_all.get(rel)
        if ref is None:
            mismatches.append(f"MISSING in water-check: {rel}")
        else:
            ediff = abs(e_t - ref["E"])
            max_e_diff = max(max_e_diff, ediff)
            if (
                ref["model"] != model
                or ref["n"] != mols.shape[0]
                or ediff > 1e-3
                or ref["hb"] != hb
                or ref["Ih"] != ih
                or ref["Ic"] != ic
                or ref["core4"] != core4
            ):
                mismatches.append(
                    f"WC MISMATCH {rel}: E={e_t:.4f} vs {ref['E']:.4f}, hb={hb} vs {ref['hb']}, "
                    f"Ih={ih} vs {ref['Ih']}, Ic={ic} vs {ref['Ic']}, core4={core4} vs {ref['core4']}"
                )

        if rel in an_ref:
            ar = an_ref[rel]
            if (
                abs(e_t - ar["E"]) > 1e-3
                or ar["core4"] != core4
                or ar["strict"] != strict_c
            ):
                mismatches.append(
                    f"AN MISMATCH {rel}: E={e_t:.4f} vs {ar['E']:.4f}, core4={core4} vs {ar['core4']}, strict={strict_c} vs {ar['strict']}"
                )

        if model == "tip4p":
            m = re.match(r"^(?:r2/)?(?:tip4p-)?n(\d+)-(noice|ice)(?:-strict|-([ABCD])-s2)?\.xyz$", rel)
            assert m, f"Unexpected filename {rel}"
            tip4p_rows.append(dict(
                n=int(m.group(1)),
                run="r2" if rel.startswith("r2/") else "r1",
                search=m.group(2),
                chain=m.group(3) or "-",
                E=e_t,
                core4=core4,
                strict=strict_c,
                hb=hb,
                Ih=ih,
                Ic=ic,
                grad=grad,
                file=rel,
            ))
        else:
            m = re.match(r"^(tip4p-2005|tip4p-ice)-n(\d+)-(noice|ice)-from-tip4p\.xyz$", rel)
            assert m, f"Unexpected other-model filename {rel}"
            other_model_E[(m.group(1), int(m.group(2)), m.group(3))] = (e_t, core4, strict_c, ih, ic, hb)

    print(f"Max |E_indep - E_water_check|: {max_e_diff:.3e} kJ/mol")
    print(f"Max |E_CODATA - E_topic| (sensitivity): {max_codata_diff:.4f} kJ/mol")
    print(f"Max rigid-body gradient across 69 files: {max_grad_all:.3e}")
    print(f"Max geometry shift across 69 files: {max_shift_all:.3e} A")
    print(f"Min O-O distance across 69 files: {min_oo_all:.4f} A")
    print(f"Mismatches: {len(mismatches)}")
    for msg in mismatches:
        print("  ", msg)

    print("\n=== 3. Per-structure Summary of 45 TIP4P Structures ===")
    for r in sorted(tip4p_rows, key=lambda x: (x["run"], x["n"], x["search"], x["chain"])):
        print(
            f"{r['n']} {r['run']} {r['search']:5s} {r['chain']}  "
            f"E={r['E']:.4f}  hb={r['hb']}  core4={r['core4']:2d}  strict={r['strict']:2d}  "
            f"grad={r['grad']:.1e}  {r['file']}"
        )

    def best(sel, conv, want_ice):
        cands = [r for r in sel if (r[conv] >= CORE_THRESH) == want_ice]
        return min(cands, key=lambda r: r["E"]) if cands else None

    sizes = sorted({r["n"] for r in tip4p_rows})

    print("\n=== 4. Reconstructed Table 1: Default Convention (core4 >= 10) ===")
    for n in sizes:
        sel = [r for r in tip4p_rows if r["n"] == n]
        a, b = best(sel, "core4", False), best(sel, "core4", True)
        diff = b["E"] - a["E"]
        ac_a = best([r for r in sel if r["run"] == "r2" and r["chain"] in "AC"], "core4", False)
        ac_b = best([r for r in sel if r["run"] == "r2" and r["chain"] in "AC"], "core4", True)
        bd_a = best([r for r in sel if r["run"] == "r2" and r["chain"] in "BD"], "core4", False)
        bd_b = best([r for r in sel if r["run"] == "r2" and r["chain"] in "BD"], "core4", True)
        ac_d = f"{ac_b['E'] - ac_a['E']:+.4f}" if (ac_a and ac_b) else "n/a"
        bd_d = f"{bd_b['E'] - bd_a['E']:+.4f}" if (bd_a and bd_b) else "n/a"
        print(
            f"n={n}: noice={a['E']:.4f} ({a['run']} {a['chain']}) | "
            f"ice={b['E']:.4f} ({b['run']} {b['chain']}, c4={b['core4']}/st={b['strict']}) | "
            f"diff={diff:+.4f} ({diff:+.2f}) | r2 AC={ac_d} | r2 BD={bd_d}"
        )

    print("\n=== 5. Reconstructed Table 2: Strict Convention (strict >= 10) ===")
    for n in sizes:
        sel = [r for r in tip4p_rows if r["n"] == n]
        a, b = best(sel, "strict", False), best(sel, "strict", True)
        a_s = f"{a['E']:.4f} ({a['run']} {a['chain']}, st={a['strict']}, src={a['search']})" if a else "none"
        b_s = f"{b['E']:.4f} ({b['run']} {b['chain']}, st={b['strict']})" if b else "none"
        d_s = f"{b['E'] - a['E']:+.4f} ({b['E'] - a['E']:+.2f})" if (a and b) else "n/a"
        print(f"n={n}: noice={a_s} | ice={b_s} | diff={d_s}")

    print("\n=== 6. Round-2 Chain Spread (max - min) & Same-Letter Paired Diffs ===")
    for n in (140, 150, 155, 160):
        en = sorted(r["E"] for r in tip4p_rows if r["n"] == n and r["run"] == "r2" and r["search"] == "noice")
        ei = sorted(r["E"] for r in tip4p_rows if r["n"] == n and r["run"] == "r2" and r["search"] == "ice")
        print(f"n={n} spread: noice={en[-1]-en[0]:.4f} (k={len(en)}), ice={ei[-1]-ei[0]:.4f} (k={len(ei)})")
        emap = {(r["search"], r["chain"]): r["E"] for r in tip4p_rows if r["n"] == n and r["run"] == "r2"}
        pairs = [f"{c}:{emap[('ice',c)]-emap[('noice',c)]:+.4f}" for c in "ABCD" if ("ice", c) in emap and ("noice", c) in emap]
        print(f"n={n} paired (ice-noice): {'  '.join(pairs)}")

    print("\n=== 7. Reconstructed Table 3: Other Rigid Models (ice - noice) ===")
    for mod in ("tip4p-2005", "tip4p-ice"):
        diffs = []
        for n in sizes:
            ei, ci, _, ihi, ici, _ = other_model_E[(mod, n, "ice")]
            en, cn, _, ihn, icn, _ = other_model_E[(mod, n, "noice")]
            diffs.append(f"{n}:{ei-en:+.4f}(c={ci}/{cn},Ih={ihi})")
        print(f"{mod:10s}: " + "  ".join(diffs))

    print("\n=== 8. Cross-check Round-2 Search Logs vs Attached XYZ Energies ===")
    log_files = sorted((base / "r2").glob("n*-*.txt"))
    log_ok = 0
    log_bad = 0
    step_counts = []
    for lf in log_files:
        txt = lf.read_text(encoding="utf-8")
        cur_out = None
        for line in txt.splitlines():
            m_cmd = re.search(r"--out\s+scratch/r2/(n\d+-(?:noice|ice)-[ABCD]-s2\.xyz)", line)
            if m_cmd:
                cur_out = "r2/" + m_cmd.group(1)
            m_end = re.match(r"^[\d.]+\s+([-\d.]+)\s+core\s+(\d+)\s+end,\s+(\d+)\s+steps", line)
            if m_end and cur_out:
                e_log = float(m_end.group(1))
                c_log = int(m_end.group(2))
                steps = int(m_end.group(3))
                step_counts.append(steps)
                match = [r for r in tip4p_rows if r["file"] == cur_out][0]
                if abs(e_log - match["E"]) < 1e-3 and c_log == match["core4"]:
                    log_ok += 1
                else:
                    log_bad += 1
                    print(f"  LOG MISMATCH {cur_out}: log=({e_log:.4f}, c={c_log}) xyz=({match['E']:.4f}, c={match['core4']})")
                cur_out = None
    print(f"Round-2 s2 log endpoints checked: {log_ok} matched, {log_bad} mismatched")
    print(f"Round-2 s2 step counts range: min={min(step_counts)}, max={max(step_counts)}")

    print("\n=== 9. Sign-Flip & Robustness Criterion Check ===")
    merged_core4 = []
    for n in sizes:
        sel = [r for r in tip4p_rows if r["n"] == n]
        merged_core4.append((n, best(sel, "core4", True)["E"] - best(sel, "core4", False)["E"]))
    flips = sum(1 for i in range(len(merged_core4) - 1) if merged_core4[i][1] * merged_core4[i + 1][1] < 0)
    print(f"Default merged diffs: {[(n, round(d, 2)) for n, d in merged_core4]}")
    print(f"Default sign flips between 140 and 170: {flips}")
    print("Note: r1-only diffs (from tip4p-n<N>-{ice,noice}.xyz, excluding -strict):")
    for n in sizes:
        en = [r["E"] for r in tip4p_rows if r["n"] == n and r["file"] == f"tip4p-n{n}-noice.xyz"][0]
        ei = [r["E"] for r in tip4p_rows if r["n"] == n and r["file"] == f"tip4p-n{n}-ice.xyz"][0]
        print(f"  r1 n={n}: ice-noice = {ei-en:+.4f} ({ei-en:+.2f})")


if __name__ == "__main__":
    main()
