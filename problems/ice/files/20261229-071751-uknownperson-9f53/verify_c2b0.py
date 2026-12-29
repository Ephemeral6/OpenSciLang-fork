#!/usr/bin/env python3
"""Independent pure-NumPy verifier for OpenSciLang record 20261226-124301-gavinnull-c2b0.

Does NOT import or run water.py, rivals.cpp, analyze.py, hydrate.py, or run.py.
Recomputes rigid TIP4P / TIP4P/2005 / TIP4P/Ice energies (with LJ/Coulomb breakdown),
analytical rigid-body gradients, geometry/connectivity checks, hydrogen bonds, CHILL+
ice cores (both core4 and strict), Kabsch O-atom displacements, primitive rings (3-8),
interior molecules (convex hull depth > 2.5 A), and Rg, and cross-checks all tables.

Usage (from repository root):
    python problems/ice/files/20261229-071751-uknownperson-9f53/verify_c2b0.py
"""
import math
import re
from pathlib import Path
import numpy as np
from scipy.spatial import ConvexHull

OH_LEN = 0.9572
HOH_RAD = math.radians(104.52)
K_COULOMB = 1389.3526
R_GAS_KJ = 0.00831446262
NEAR_CUTOFF = 3.5
CONN_CUTOFF = 4.0
MIN_OO_VALID = 2.3
MAX_SHIFT_VALID = 0.01
HB_COS_LIMIT = -math.cos(math.radians(30.0))


def _lj_from_eps_sigma(q, d, eps_over_k, sigma):
    four_eps = 4.0 * eps_over_k * R_GAS_KJ
    return q, d, four_eps * sigma**12, four_eps * sigma**6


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
        coords[k] = (float(parts[1]), float(parts[2]), float(parts[3]))
    assert nat % 3 == 0 and labels == ["O", "H", "H"] * (nat // 3)
    assert np.all(np.isfinite(coords))
    return model, coords.reshape(-1, 3, 3)


def rigidify(mols: np.ndarray):
    o = mols[:, 0, :]
    u = mols[:, 1, :] - o
    v = mols[:, 2, :] - o
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    z = u + v
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    x = u - v
    x /= np.linalg.norm(x, axis=1, keepdims=True)
    c, s = OH_LEN * math.cos(HOH_RAD / 2.0), OH_LEN * math.sin(HOH_RAD / 2.0)
    new = np.empty_like(mols)
    new[:, 0, :] = o
    new[:, 1, :] = o + c * z + s * x
    new[:, 2, :] = o + c * z - s * x
    return new, float(np.linalg.norm(new - mols, axis=2).max())


def eval_energy(mols: np.ndarray, model: str):
    q, d_om, a12, c6 = MODELS[model]
    n = mols.shape[0]
    o, h1, h2 = mols[:, 0, :], mols[:, 1, :], mols[:, 2, :]
    bis = h1 + h2 - 2.0 * o
    bis /= np.linalg.norm(bis, axis=1, keepdims=True)
    sites = np.stack([h1, h2, o + d_om * bis], axis=1)
    charges = np.array([q, q, -2.0 * q])

    d_oo = o[:, None, :] - o[None, :, :]
    r2_oo = np.sum(d_oo * d_oo, axis=2)
    np.fill_diagonal(r2_oo, np.inf)
    iu = np.triu_indices(n, k=1)
    min_oo = float(np.sqrt(r2_oo[iu].min()))
    inv_r2 = 1.0 / r2_oo
    inv_r6 = inv_r2**3
    inv_r12 = inv_r6 * inv_r6
    e_lj = 0.5 * float(np.sum(a12 * inv_r12 - c6 * inv_r6))
    f_o = np.sum(((12.0 * a12 * inv_r12 - 6.0 * c6 * inv_r6) * inv_r2)[:, :, None] * d_oo, axis=1)

    e_coul = 0.0
    f_sites = np.zeros_like(sites)
    for a in range(3):
        pa, qa = sites[:, a, :], charges[a]
        for b in range(3):
            pb, qb = sites[:, b, :], charges[b]
            d_ab = pa[:, None, :] - pb[None, :, :]
            r2 = np.sum(d_ab * d_ab, axis=2)
            np.fill_diagonal(r2, np.inf)
            inv_r = 1.0 / np.sqrt(r2)
            e_pair = K_COULOMB * qa * qb * inv_r
            e_coul += 0.5 * float(np.sum(e_pair))
            f_sites[:, a, :] += np.sum((e_pair * inv_r * inv_r)[:, :, None] * d_ab, axis=1)

    f_tot = f_o + np.sum(f_sites, axis=1)
    torque = np.sum(np.cross(sites - o[:, None, :], f_sites), axis=1)
    max_grad = float(max(np.abs(f_tot).max(), np.abs(torque).max()))
    return e_lj + e_coul, e_lj, e_coul, max_grad, min_oo, r2_oo


def is_connected(r2_oo: np.ndarray, cut: float = CONN_CUTOFF) -> bool:
    n = r2_oo.shape[0]
    adj = r2_oo < cut * cut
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


def hbond_pairs(mols: np.ndarray, r2_oo: np.ndarray):
    o = mols[:, 0, :]
    near = r2_oo < NEAR_CUTOFF * NEAR_CUTOFF
    i_idx, j_idx = np.nonzero(near)
    pairs = set()
    total = 0
    for h_idx in (1, 2):
        h = mols[:, h_idx, :]
        oh_u = o - h
        oh_u /= np.linalg.norm(oh_u, axis=1, keepdims=True)
        vec = o[j_idx] - h[i_idx]
        vec /= np.linalg.norm(vec, axis=1, keepdims=True)
        hit = np.sum(oh_u[i_idx] * vec, axis=1) < HB_COS_LIMIT
        total += int(hit.sum())
        for a, b in zip(i_idx[hit], j_idx[hit]):
            pairs.add((int(a), int(b)))
    return total, pairs


def _p3(x):
    return 0.5 * (5.0 * x * x * x - 3.0 * x)


def chill_plus(mols: np.ndarray, r2_oo: np.ndarray, strict: bool = False):
    o = mols[:, 0, :]
    n = o.shape[0]
    cut2 = NEAR_CUTOFF * NEAR_CUTOFF
    near = []
    for i in range(n):
        js = np.flatnonzero(r2_oo[i] < cut2)
        if not strict:
            js = js[np.argsort(r2_oo[i, js])[:4]]
        near.append([int(j) for j in js])
    ways = []
    for i in range(n):
        if near[i]:
            d = o[near[i]] - o[i]
            ways.append(d / np.linalg.norm(d, axis=1, keepdims=True))
        else:
            ways.append(np.zeros((0, 3)))
    self_n = [float(np.sum(_p3(w @ w.T))) if len(w) else 0.0 for w in ways]
    kind = [""] * n
    for i in range(n):
        if len(near[i]) != 4:
            continue
        stag = ecl = 0
        for j in near[i]:
            den = self_n[i] * self_n[j]
            c = float(np.sum(_p3(ways[i] @ ways[j].T))) / math.sqrt(den) if den > 1e-12 else 0.0
            if c <= -0.8:
                stag += 1
            elif -0.35 <= c <= 0.25:
                ecl += 1
        if stag == 4:
            kind[i] = "Ic"
        elif stag == 3 and ecl == 1:
            kind[i] = "Ih"
    near_sets = [set(js) for js in near]
    best, seen = [], set()
    for i in range(n):
        if not kind[i] or i in seen:
            continue
        comp, todo = [], [i]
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
    return kind.count("Ih"), kind.count("Ic"), len(best)


def kabsch_displacements(o_old: np.ndarray, o_new: np.ndarray):
    """Exact least-squares proper rotation (det=+1) superposition of indexed O atoms."""
    p = o_old - o_old.mean(axis=0, keepdims=True)
    q = o_new - o_new.mean(axis=0, keepdims=True)
    h = q.T @ p
    u, _, vt = np.linalg.svd(h)
    r = u @ vt
    if np.linalg.det(r) < 0:
        u[:, -1] *= -1.0
        r = u @ vt
    q_rot = q @ r
    disp = np.linalg.norm(q_rot - p, axis=1)
    return disp


def chordless_rings(n: int, undirected_edges, max_k: int = 8):
    adj = [sorted(s) for s in [set() for _ in range(n)]]
    sets = [set() for _ in range(n)]
    for i, j in undirected_edges:
        sets[i].add(j)
        sets[j].add(i)
    adj = [sorted(s) for s in sets]
    # BFS all-pairs shortest paths (capped at max_k)
    dist = np.full((n, n), 99, dtype=np.int32)
    for s in range(n):
        dist[s, s] = 0
        q = [s]
        d = 0
        while q and d < max_k:
            d += 1
            nxt = []
            for a in q:
                for b in adj[a]:
                    if dist[s, b] == 99:
                        dist[s, b] = d
                        nxt.append(b)
            q = nxt
    counts = {}
    for s in range(n):
        # DFS only through nodes >= s; prune if dist[b, s] > remaining steps
        stack = [([s], {s})]
        while stack:
            path, vis = stack.pop()
            a = path[-1]
            rem = max_k - len(path)
            for b in adj[a]:
                if b == s:
                    k = len(path)
                    if k >= 3 and path[1] < path[-1]:
                        # Check chordlessness via distance matrix
                        ok = True
                        for ii in range(k):
                            ri = path[ii]
                            for jj in range(ii + 1, k):
                                if dist[ri, path[jj]] != min(jj - ii, k - (jj - ii)):
                                    ok = False
                                    break
                            if not ok:
                                break
                        if ok:
                            counts[k] = counts.get(k, 0) + 1
                elif b > s and b not in vis and rem >= 1 and dist[b, s] <= rem:
                    # Reject b if it has a chord to any interior vertex already in path[:-1]
                    if any(dist[b, u] == 1 for u in path[1:-1]):
                        continue
                    stack.append((path + [b], vis | {b}))
    return counts


def parse_check_txt(path: Path):
    out = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(
            r"^\S+/([^/\s]+\.xyz):\s+(tip4p(?:-2005|-ice)?)\s+n\s*=\s*(\d+)\s+E\s*=\s*([-\d.]+)\s+kJ/mol.*"
            r"hydrogen bonds\s+(\d+)\s+Ih\s+(\d+)\s+Ic\s+(\d+)\s+largest group\s+(\d+)",
            line.strip(),
        )
        if m:
            out[m.group(1)] = dict(
                model=m.group(2), n=int(m.group(3)), E=float(m.group(4)),
                hb=int(m.group(5)), Ih=int(m.group(6)), Ic=int(m.group(7)), core4=int(m.group(8)),
            )
    return out


def main():
    base = Path("problems/ice/files/20261226-124301-gavinnull-c2b0")
    print("=== 1. Positive Control & Prior Reference Structures ===")
    _, n20_raw = read_xyz(Path("problems/ice/files/ice-baseline/n20.xyz"))
    n20, sh20 = rigidify(n20_raw)
    e20, _, _, g20, _, _ = eval_energy(n20, "tip4p")
    print(f"n20.xyz (tip4p): E={e20:.5f} kJ/mol  max_grad={g20:.2e}  max_shift={sh20:.2e}")

    prior = {}
    prior_paths = {
        ("tip4p", 150, "noice"): "problems/ice/files/ice-baseline-tip4p-check/tip4p-n150-from-tip4p-ice.xyz",
        ("tip4p", 150, "ice"): "problems/ice/files/ice-baseline-tip4p-check/tip4p-n150-ice-from-tip4p-ice.xyz",
        ("tip4p", 175, "noice"): "problems/ice/files/ice-baseline-tip4p-check/tip4p-n175-from-tip4p-ice.xyz",
        ("tip4p", 175, "ice"): "problems/ice/files/ice-baseline-tip4p-check/tip4p-n175-ice-from-tip4p-ice.xyz",
        ("tip4p-2005", 150, "noice"): "problems/ice/files/ice-baseline-tip4p-check/tip4p-2005-n150-from-tip4p-ice.xyz",
        ("tip4p-2005", 150, "ice"): "problems/ice/files/ice-baseline-tip4p-check/tip4p-2005-n150-ice-from-tip4p-ice.xyz",
        ("tip4p-2005", 175, "noice"): "problems/ice/files/ice-baseline-tip4p-check/tip4p-2005-n175-from-tip4p-ice.xyz",
        ("tip4p-2005", 175, "ice"): "problems/ice/files/ice-baseline-tip4p-check/tip4p-2005-n175-ice-from-tip4p-ice.xyz",
        ("tip4p-ice", 150, "noice"): "problems/ice/files/ice-baseline/tip4p-ice-n150.xyz",
        ("tip4p-ice", 150, "ice"): "problems/ice/files/ice-baseline/tip4p-ice-n150-ice.xyz",
        ("tip4p-ice", 175, "noice"): "problems/ice/files/ice-baseline/tip4p-ice-n175.xyz",
        ("tip4p-ice", 175, "ice"): "problems/ice/files/ice-baseline/tip4p-ice-n175-ice.xyz",
    }
    prior_mols = {}
    for key, pstr in prior_paths.items():
        mod, raw = read_xyz(Path(pstr))
        mols, _ = rigidify(raw)
        e, elj, ec, g, _, r2 = eval_energy(mols, mod)
        _, _, c4 = chill_plus(mols, r2, strict=False)
        _, _, st = chill_plus(mols, r2, strict=True)
        prior[key] = (e, elj, ec, c4, st)
        prior_mols[key] = mols
        print(f"Prior {key[0]:10s} n={key[1]} {key[2]:5s}: E={e:.4f} (LJ={elj:.2f}, Coul={ec:.2f}) core4={c4:2d} strict={st:2d} grad={g:.1e}")

    print("\n=== 2. Independent Verification of ALL 21 Attached Structures ===")
    chk = parse_check_txt(base / "check.txt")
    files = sorted(base.glob("*.xyz"))
    print(f"Found {len(files)} XYZ files")
    res = {}
    mols_map = {}
    mismatches = []
    max_ediff = 0.0
    max_grad = 0.0
    max_shift = 0.0
    min_oo_all = math.inf

    for p in files:
        mod, raw = read_xyz(p)
        mols, sh = rigidify(raw)
        e, elj, ec, g, min_oo, r2 = eval_energy(mols, mod)
        conn = is_connected(r2)
        hb, hbp = hbond_pairs(mols, r2)
        ih, ic, c4 = chill_plus(mols, r2, strict=False)
        _, _, st = chill_plus(mols, r2, strict=True)
        res[p.name] = dict(model=mod, n=len(mols), E=e, LJ=elj, Coul=ec, grad=g, shift=sh,
                           min_oo=min_oo, conn=conn, hb=hb, hbp=hbp, Ih=ih, Ic=ic, core4=c4, strict=st)
        mols_map[p.name] = mols
        max_grad = max(max_grad, g)
        max_shift = max(max_shift, sh)
        min_oo_all = min(min_oo_all, min_oo)
        assert sh <= MAX_SHIFT_VALID and min_oo >= MIN_OO_VALID and conn, f"Invalid {p.name}"
        ref = chk.get(p.name)
        if ref is None:
            mismatches.append(f"MISSING {p.name}")
        else:
            ed = abs(e - ref["E"])
            max_ediff = max(max_ediff, ed)
            if (ref["model"] != mod or ref["n"] != len(mols) or ed > 1e-3 or
                ref["hb"] != hb or ref["Ih"] != ih or ref["Ic"] != ic or ref["core4"] != c4):
                mismatches.append(f"MISMATCH {p.name}: E={e:.4f} vs {ref['E']:.4f}, hb={hb} vs {ref['hb']}, c4={c4} vs {ref['core4']}")
        print(f"{p.name:36s} {mod:10s} n={len(mols)} E={e:11.4f} hb={hb:3d} Ih={ih:2d} Ic={ic:2d} c4={c4:2d} st={st:2d} grad={g:.1e}")

    print(f"Max |E - check.txt|: {max_ediff:.3e} kJ/mol | max_grad={max_grad:.2e} | max_shift={max_shift:.2e} A | min_OO={min_oo_all:.4f} A | mismatches={len(mismatches)}")
    for msg in mismatches:
        print(" ", msg)

    print("\n=== 3. Reconstructed Table 1 (TIP4P) + LJ/Coulomb Breakdown ===")
    for n in (150, 175):
        p_no = prior[("tip4p", n, "noice")]
        p_ic = prior[("tip4p", n, "ice")]
        r_no = res[f"tip4p-n{n}.xyz"]
        r_ic = res[f"tip4p-n{n}-ice.xyz"]
        old_g = p_ic[0] - p_no[0]
        new_g = r_ic["E"] - r_no["E"]
        print(f"n={n} noice: {p_no[0]:.4f} -> {r_no['E']:.4f} (dE={r_no['E']-p_no[0]:+.4f}: dLJ={r_no['LJ']-p_no[1]:+.4f}, dCoul={r_no['Coul']-p_no[2]:+.4f}, c4={r_no['core4']}/st={r_no['strict']})")
        print(f"n={n} ice  : {p_ic[0]:.4f} (c4={p_ic[3]}/st={p_ic[4]}) -> {r_ic['E']:.4f} (dE={r_ic['E']-p_ic[0]:+.4f}: dLJ={r_ic['LJ']-p_ic[1]:+.4f}, dCoul={r_ic['Coul']-p_ic[2]:+.4f}, c4={r_ic['core4']}/st={r_ic['strict']})")
        print(f"n={n} gap  : old={old_g:+.4f} ({old_g:+.2f}) -> new={new_g:+.4f} ({new_g:+.2f})  change={new_g-old_g:+.4f}")
    print(f"tip4p-n175-second.xyz vs best: +{res['tip4p-n175-second.xyz']['E'] - res['tip4p-n175.xyz']['E']:.4f} kJ/mol")

    print("\n=== 4. Reconstructed Table 2 (TIP4P/2005 & TIP4P/Ice) ===")
    for mod in ("tip4p-2005", "tip4p-ice"):
        for n in (150, 175):
            p_no = prior[(mod, n, "noice")][0]
            p_ic = prior[(mod, n, "ice")][0]
            r_no = res[f"{mod}-n{n}.xyz"]["E"]
            r_ic = res[f"{mod}-n{n}-ice.xyz"]["E"]
            c4_ic = res[f"{mod}-n{n}-ice.xyz"]["core4"]
            st_ic = res[f"{mod}-n{n}-ice.xyz"]["strict"]
            print(f"{mod:10s} n={n}: noice {p_no:.4f}->{r_no:.4f} | ice {p_ic:.4f}->{r_ic:.4f} (c4={c4_ic}/st={st_ic}) | old={p_ic-p_no:+.4f} new={r_ic-r_no:+.4f}")

    print("\n=== 5. Kabsch O-Atom Least-Squares Displacements (Indexed) ===")
    pairs_kabsch = [
        ("175 noice", prior_mols[("tip4p", 175, "noice")][:, 0], mols_map["tip4p-n175.xyz"][:, 0]),
        ("150 noice", prior_mols[("tip4p", 150, "noice")][:, 0], mols_map["tip4p-n150.xyz"][:, 0]),
        ("175 ice",   prior_mols[("tip4p", 175, "ice")][:, 0],   mols_map["tip4p-n175-ice.xyz"][:, 0]),
        ("150 ice",   prior_mols[("tip4p", 150, "ice")][:, 0],   mols_map["tip4p-n150-ice.xyz"][:, 0]),
    ]
    for label, o1, o2 in pairs_kabsch:
        disp = kabsch_displacements(o1, o2)
        gt1 = np.flatnonzero(disp > 1.0)
        order = np.argsort(-disp)[:5]
        top_str = ", ".join(f"#{int(i)}:{disp[i]:.2f}A" for i in order)
        print(f"{label:10s}: n>1A={len(gt1)}  median={np.median(disp):.3f}A  max={disp.max():.3f}A  top5=[{top_str}]")

    print("\n=== 6. Reconstructed Table 3 (Structural Descriptors vs rings.txt) ===")
    ring_targets = [
        ("tip4p-n150.xyz", mols_map["tip4p-n150.xyz"]),
        ("tip4p-n150-ice.xyz", mols_map["tip4p-n150-ice.xyz"]),
        ("tip4p-n175.xyz", mols_map["tip4p-n175.xyz"]),
        ("tip4p-n175-second.xyz", mols_map["tip4p-n175-second.xyz"]),
        ("tip4p-n175-ice.xyz", mols_map["tip4p-n175-ice.xyz"]),
        ("tip4p-n175-from-si-hydrate.xyz", mols_map["tip4p-n175-from-si-hydrate.xyz"]),
        ("tip4p-n150-from-tip4p-ice.xyz", prior_mols[("tip4p", 150, "noice")]),
        ("tip4p-n175-from-tip4p-ice.xyz", prior_mols[("tip4p", 175, "noice")]),
        ("tip4p-n175-ice-from-tip4p-ice.xyz", prior_mols[("tip4p", 175, "ice")]),
    ]
    for fname, mols in ring_targets:
        n = len(mols)
        o = mols[:, 0]
        d_oo = o[:, None, :] - o[None, :, :]
        r2 = np.sum(d_oo * d_oo, axis=2)
        np.fill_diagonal(r2, np.inf)
        hb_cnt, hbp = hbond_pairs(mols, r2)
        don = np.zeros(n, dtype=int)
        acc = np.zeros(n, dtype=int)
        for i, j in hbp:
            don[i] += 1
            acc[j] += 1
        full = int(((don == 2) & (acc == 2)).sum())
        hull = ConvexHull(o)
        depth = (-(hull.equations[:, :3] @ o.T + hull.equations[:, 3:4])).min(axis=0)
        inner = int((depth > 2.5).sum())
        rc = chordless_rings(n, {tuple(sorted(e)) for e in hbp}, max_k=8)
        rg = float(np.sqrt(np.sum((o - o.mean(axis=0)) ** 2, axis=1).mean()))
        rstr = "/".join(str(rc.get(k, 0)) for k in range(3, 9))
        print(f"{fname:34s} hb={hb_cnt:3d} 2D2A={full:3d} inner={inner:2d} rings={rstr:18s} Rg={rg:.2f}")

    print("\n=== 7. Reconstructed Table 4 (Uncompetitive Starts, delta vs best of class) ===")
    neg_rows = [
        ("tip4p-n150-from-n175.xyz", "tip4p-n150.xyz"),
        ("tip4p-n150-from-sii-hydrate.xyz", "tip4p-n150.xyz"),
        ("tip4p-n150-from-si-hydrate.xyz", "tip4p-n150.xyz"),
        ("tip4p-n175-from-n150.xyz", "tip4p-n175.xyz"),
        ("tip4p-n175-from-sii-hydrate.xyz", "tip4p-n175.xyz"),
        ("tip4p-n175-from-si-hydrate.xyz", "tip4p-n175.xyz"),
        ("tip4p-n175-ice-from-n200-seed75.xyz", "tip4p-n175-ice.xyz"),
        ("tip4p-n175-ice-from-n200-seed76.xyz", "tip4p-n175-ice.xyz"),
    ]
    for fn, best_fn in neg_rows:
        e = res[fn]["E"]
        eb = res[best_fn]["E"]
        print(f"{fn:38s} E={e:.4f}  c4={res[fn]['core4']:2d}  st={res[fn]['strict']:2d}  above_best={e - eb:+.4f} ({e - eb:.2f})")


if __name__ == "__main__":
    main()
