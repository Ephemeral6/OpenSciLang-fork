#!/usr/bin/env python3
"""Independent pure-NumPy verifier for OpenSciLang record 20261226-174410-ephemeral6-4ec5.

Does NOT import or run water.py or hflip.py.
Recomputes all 10 positive-control starting structures, all 7 rearranged attached structures
(energy with LJ/Coulomb breakdown, rigid-body gradient, geometry shift, min O-O, connectivity,
H-bonds, core4 and strict CHILL+ ice cores), Kabsch O-atom displacements, donor-assignment
changes, dangling-H count changes, and audits all 10 greedy JSON logs and all 6 sample JSON logs.

Usage (from repository root):
    python problems/ice/files/20261229-072024-uknownperson-0766/verify_4ec5.py
"""
import json
import math
import re
from pathlib import Path
import numpy as np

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


def hbond_graph(mols: np.ndarray, r2_oo: np.ndarray):
    o = mols[:, 0, :]
    n = len(mols)
    near = r2_oo < NEAR_CUTOFF * NEAR_CUTOFF
    i_idx, j_idx = np.nonzero(near)
    directed = []
    don_sets = [set() for _ in range(n)]
    dangling = 0
    per_h_bound = np.zeros((n, 2), dtype=bool)
    for h_pos, h_idx in enumerate((1, 2)):
        h = mols[:, h_idx, :]
        oh_u = o - h
        oh_u /= np.linalg.norm(oh_u, axis=1, keepdims=True)
        vec = o[j_idx] - h[i_idx]
        vec /= np.linalg.norm(vec, axis=1, keepdims=True)
        hit = np.sum(oh_u[i_idx] * vec, axis=1) < HB_COS_LIMIT
        for a, b in zip(i_idx[hit], j_idx[hit]):
            ia, ib = int(a), int(b)
            directed.append((ia, ib))
            don_sets[ia].add(ib)
            per_h_bound[ia, h_pos] = True
    dangling = int((~per_h_bound).sum())
    undirected = {tuple(sorted(e)) for e in directed}
    return len(directed), don_sets, undirected, dangling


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


def kabsch_disp(o1: np.ndarray, o2: np.ndarray):
    p = o1 - o1.mean(axis=0, keepdims=True)
    q = o2 - o2.mean(axis=0, keepdims=True)
    u, _, vt = np.linalg.svd(q.T @ p)
    r = u @ vt
    if np.linalg.det(r) < 0:
        u[:, -1] *= -1.0
        r = u @ vt
    disp = np.linalg.norm(q @ r - p, axis=1)
    return float(disp.max()), float(np.sqrt(np.mean(disp * disp)))


def parse_water_check(path: Path):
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
    base = Path("problems/ice/files/20261226-174410-ephemeral6-4ec5")
    logs = base / "logs"

    print("=== 1. Positive Controls (10 Starting Structures from control.txt) ===")
    starts_paths = {
        "n12.xyz": "problems/ice/files/ice-baseline/n12.xyz",
        "n20.xyz": "problems/ice/files/ice-baseline/n20.xyz",
        "tip4p-n90.xyz": "problems/ice/files/ice-baseline/tip4p-n90.xyz",
        "tip4p-n90-ice.xyz": "problems/ice/files/ice-baseline/tip4p-n90-ice.xyz",
        "n140-ice-B-s2.xyz": "problems/ice/files/20261226-115759-gavinnull-f546/r2/n140-ice-B-s2.xyz",
        "n140-noice-D-s2.xyz": "problems/ice/files/20261226-115759-gavinnull-f546/r2/n140-noice-D-s2.xyz",
        "tip4p-n160-ice.xyz": "problems/ice/files/20261226-115759-gavinnull-f546/tip4p-n160-ice.xyz",
        "tip4p-n160-noice.xyz": "problems/ice/files/20261226-115759-gavinnull-f546/tip4p-n160-noice.xyz",
        "tip4p-ice-n123-ice.xyz": "problems/ice/files/ice-baseline/tip4p-ice-n123-ice.xyz",
        "tip4p-2005-n123.xyz": "problems/ice/files/ice-baseline/tip4p-2005-n123.xyz",
    }
    ctrl_ref = parse_water_check(base / "control.txt")
    start_data = {}
    ctrl_bad = 0
    for key, pstr in starts_paths.items():
        mod, raw = read_xyz(Path(pstr))
        mols, sh = rigidify(raw)
        e, elj, ec, g, min_oo, r2 = eval_energy(mols, mod)
        hb, don, und, dang = hbond_graph(mols, r2)
        ih, ic, c4 = chill_plus(mols, r2, strict=False)
        _, _, st = chill_plus(mols, r2, strict=True)
        start_data[key] = dict(model=mod, mols=mols, E=e, LJ=elj, Coul=ec, hb=hb, don=don, und=und, dang=dang, core4=c4, strict=st)
        ref = ctrl_ref[key]
        ed = abs(e - ref["E"])
        ok = (ed < 1e-3 and hb == ref["hb"] and ih == ref["Ih"] and ic == ref["Ic"] and c4 == ref["core4"])
        if not ok:
            ctrl_bad += 1
        print(f"{key:24s} {mod:10s} n={len(mols):3d} E={e:10.4f} hb={hb:3d} dang={dang:2d} c4={c4:2d} st={st:2d} grad={g:.2e} dRef={ed:.1e}")
    print(f"Positive control mismatches vs control.txt: {ctrl_bad}")

    print("\n=== 2. All 7 Rearranged Attached Structures (vs water-check.txt) ===")
    wc_ref = parse_water_check(base / "water-check.txt")
    end_data = {}
    wc_bad = 0
    max_ediff = 0.0
    max_grad = 0.0
    max_shift = 0.0
    min_oo_all = math.inf
    for p in sorted(base.glob("*.xyz")):
        mod, raw = read_xyz(p)
        mols, sh = rigidify(raw)
        e, elj, ec, g, min_oo, r2 = eval_energy(mols, mod)
        conn = is_connected(r2)
        hb, don, und, dang = hbond_graph(mols, r2)
        ih, ic, c4 = chill_plus(mols, r2, strict=False)
        _, _, st = chill_plus(mols, r2, strict=True)
        assert sh <= MAX_SHIFT_VALID and min_oo >= MIN_OO_VALID and conn
        end_data[p.name] = dict(model=mod, mols=mols, E=e, LJ=elj, Coul=ec, hb=hb, don=don, und=und, dang=dang, Ih=ih, Ic=ic, core4=c4, strict=st, grad=g)
        ref = wc_ref[p.name]
        ed = abs(e - ref["E"])
        max_ediff = max(max_ediff, ed)
        max_grad = max(max_grad, g)
        max_shift = max(max_shift, sh)
        min_oo_all = min(min_oo_all, min_oo)
        if not (ed < 1e-3 and hb == ref["hb"] and ih == ref["Ih"] and ic == ref["Ic"] and c4 == ref["core4"]):
            wc_bad += 1
        print(f"{p.name:28s} E={e:10.4f} hb={hb:3d} dang={dang:2d} Ih={ih:2d} Ic={ic:2d} c4={c4:2d} st={st:2d} grad={g:.2e}")
    print(f"Max |E - water-check.txt|: {max_ediff:.3e} | max_grad={max_grad:.2e} | max_shift={max_shift:.2e} A | min_OO={min_oo_all:.4f} A | mismatches={wc_bad}")

    print("\n=== 3. Rearrangement Structural Diffs (Start -> End) & LJ/Coulomb Breakdown ===")
    pairs = [
        ("90 ice s7",    "tip4p-n90-ice.xyz",    "tip4p-n90-ice.xyz"),
        ("140 ice s7",   "n140-ice-B-s2.xyz",    "tip4p-n140-ice.xyz"),
        ("140 noice s7", "n140-noice-D-s2.xyz",  "tip4p-n140-noice.xyz"),
        ("160 ice s7",   "tip4p-n160-ice.xyz",   "tip4p-n160-ice.xyz"),
        ("160 noice s7", "tip4p-n160-noice.xyz", "tip4p-n160-noice.xyz"),
        ("160 ice s8",   "tip4p-n160-ice.xyz",   "tip4p-n160-ice-seed8.xyz"),
        ("160 noice s8", "tip4p-n160-noice.xyz", "tip4p-n160-noice-seed8.xyz"),
    ]
    for label, sname, ename in pairs:
        s, e = start_data[sname], end_data[ename]
        o_max, o_rms = kabsch_disp(s["mols"][:, 0], e["mols"][:, 0])
        don_chg = sum(1 for a, b in zip(s["don"], e["don"]) if a != b)
        und_sym = len(s["und"] ^ e["und"])
        d_dang = e["dang"] - s["dang"]
        print(
            f"{label:13s}: dE={e['E']-s['E']:+7.4f} (dLJ={e['LJ']-s['LJ']:+6.2f}, dCoul={e['Coul']-s['Coul']:+6.2f}) "
            f"| c4 {s['core4']:2d}->{e['core4']:2d} st {s['strict']:2d}->{e['strict']:2d} "
            f"| Omax={o_max:.3f}A Orms={o_rms:.3f}A | don_chg={don_chg:2d} und_diff={und_sym:2d} d_dang={d_dang:+d}"
        )

    print("\n=== 4. Audit All 10 Greedy JSON Logs ===")
    total_s = 0.0
    for jf in sorted(logs.glob("greedy-*.json")):
        d = json.loads(jf.read_text(encoding="utf-8"))
        rds = d["rounds"]
        acc = [r for r in rds if r.get("accepted")]
        sec_end = rds[-1]["seconds"] if rds else 0
        total_s += sec_end
        cur_e = d["E_start_relaxed"]
        e_600 = cur_e
        for r in rds:
            if r.get("accepted"):
                cur_e += r["gain"]
            if r["seconds"] <= 600:
                e_600 = cur_e
        zero_gain = sum(1 for r in rds if abs(r.get("gain", 1.0)) < 1e-9)
        moves_str = ", ".join(f"{r['move'][0]}({r['move'][1]}):{r['gain']:+.4f}" for r in acc)
        print(
            f"{jf.name:33s}: start={d['E_start_relaxed']:10.4f} | rounds={len(rds):3d} sec={sec_end:4d} "
            f"| E@600s={e_600:10.4f} end={cur_e:10.4f} | acc={len(acc)} zero_gain={zero_gain} [{moves_str}]"
        )
    print(f"Total greedy wall/CPU seconds (summed across 10 logs): {total_s:.0f} s ({total_s/3600:.2f} h)")

    print("\n=== 5. Reconstructed Gap Table (ice - no-ice, kJ/mol) ===")
    g90_prior = start_data["tip4p-n90-ice.xyz"]["E"] - start_data["tip4p-n90.xyz"]["E"]
    g90_s7 = end_data["tip4p-n90-ice.xyz"]["E"] - start_data["tip4p-n90.xyz"]["E"]
    g140_prior = start_data["n140-ice-B-s2.xyz"]["E"] - start_data["n140-noice-D-s2.xyz"]["E"]
    g140_s7 = end_data["tip4p-n140-ice.xyz"]["E"] - end_data["tip4p-n140-noice.xyz"]["E"]
    g160_prior = start_data["tip4p-n160-ice.xyz"]["E"] - start_data["tip4p-n160-noice.xyz"]["E"]
    g160_s7 = end_data["tip4p-n160-ice.xyz"]["E"] - end_data["tip4p-n160-noice.xyz"]["E"]
    g160_s8 = end_data["tip4p-n160-ice-seed8.xyz"]["E"] - end_data["tip4p-n160-noice-seed8.xyz"]["E"]
    # 600s values from logs
    def e_at(jname, t=600):
        d = json.loads((logs / jname).read_text(encoding="utf-8"))
        cur = d["E_start_relaxed"]
        ans = cur
        for r in d["rounds"]:
            if r.get("accepted"):
                cur += r["gain"]
            if r["seconds"] <= t:
                ans = cur
        return ans
    g140_s7_600 = e_at("greedy-g-tip4p-n140-ice.json") - e_at("greedy-g-tip4p-n140-noice.json")
    g160_s7_600 = e_at("greedy-g-tip4p-n160-ice.json") - e_at("greedy-g-tip4p-n160-noice.json")
    g160_comb = min(end_data["tip4p-n160-ice.xyz"]["E"], end_data["tip4p-n160-ice-seed8.xyz"]["E"]) - min(end_data["tip4p-n160-noice.xyz"]["E"], end_data["tip4p-n160-noice-seed8.xyz"]["E"])
    print(f"n=90 : prior={g90_prior:+.4f} ({g90_prior:+.2f}) | s7@600s={g90_s7:+.4f} ({g90_s7:+.2f})")
    print(f"n=140: prior={g140_prior:+.4f} ({g140_prior:+.2f}) | s7@600s={g140_s7_600:+.4f} ({g140_s7_600:+.2f}) | s7@1200s={g140_s7:+.4f} ({g140_s7:+.2f})")
    print(f"n=160: prior={g160_prior:+.4f} ({g160_prior:+.2f}) | s7@600s={g160_s7_600:+.4f} ({g160_s7_600:+.2f}) | s7@1200s={g160_s7:+.4f} ({g160_s7:+.2f}) | s8@600s={g160_s8:+.4f} ({g160_s8:+.2f}) | combined={g160_comb:+.4f} ({g160_comb:+.2f})")

    print("\n=== 6. Audit All 6 Random-Sampling JSON Logs (E - E_start_relaxed) ===")
    tot_samp_s = 0.0
    for jf in sorted(logs.glob("sample-*.json")):
        d = json.loads(jf.read_text(encoding="utf-8"))
        e0 = d["E_start_relaxed"]
        runs = d["runs"]
        de = np.array([r["E"] - e0 for r in runs], dtype=np.float64)
        kept_frac = sum(1 for r in runs if r.get("kept_assignment") == 1)
        tot_samp_s += sum(r.get("seconds", 0.0) for r in runs)
        max_f = max(r.get("force", 0.0) for r in runs)
        print(
            f"{jf.name:30s}: N={len(runs):2d} K={runs[0]['flips']:3d} "
            f"min={de.min():+6.2f} med={np.median(de):+6.2f} max={de.max():+6.2f} "
            f"| kept={kept_frac:2d}/{len(runs):2d} max_force={max_f:.1e}"
        )
    print(f"Total sampling seconds: {tot_samp_s:.1f} s ({(total_s + tot_samp_s)/3600:.2f} h combined)")


if __name__ == "__main__":
    main()
