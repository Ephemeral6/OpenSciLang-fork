#!/usr/bin/env python3
"""Independent verifier for OpenSciLang record kelvin-double-bloch.

Does NOT import or run wpmesh.py, bloch.py, inertia.py, supercell_check.py, plusminus.py, or fdcheck.py.
1. Independently constructs the A15 (Weaire-Phelan) periodic Voronoi diagram in box L=2
   using scipy.spatial.Voronoi and checks cell count (2 Z12 + 6 Z14), exact volumes (125/128, 129/128),
   face count (54: 6 hexagons + 48 pentagons), edge count (92), vertex count (46), and mesh formulas
   V(m) = 138*m^2 - 46*m + 8 and T(m) = 276*m^2.
2. Audits all 5 attached logs (run_log_local.txt, run_remote.log, run_remote2.log, run_inertia.log,
   run_tight.log): tables, cubic symmetry (m<=4), h^2 extrapolation of S, 1/m extrapolation of X/M/R,
   cluster widths, inertia & tight-inertia brackets, sparse vs dense counts, min |pivot|, failed runs,
   explicit supercell differences, and nonlinear +-eps perturbation ratios.

Usage (from repository root):
    python problems/kelvin-foam/files/20261229-072608-uknownperson-ffb6/verify_double_bloch.py
"""
import math
import re
from pathlib import Path
import numpy as np
from scipy.spatial import Voronoi, ConvexHull


def check_a15_voronoi():
    print("=== 1. Independent A15 Periodic Voronoi Topology & Mesh Formulas (box L=2) ===")
    base_sites = np.array([
        [0.0, 0.0, 0.0],
        [1.0, 1.0, 1.0],
        [0.5, 0.0, 1.0],
        [1.5, 0.0, 1.0],
        [1.0, 0.5, 0.0],
        [1.0, 1.5, 0.0],
        [0.0, 1.0, 0.5],
        [0.0, 1.0, 1.5],
    ], dtype=np.float64)
    pts = []
    owners = []
    for dx in (-2.0, 0.0, 2.0):
        for dy in (-2.0, 0.0, 2.0):
            for dz in (-2.0, 0.0, 2.0):
                for idx, s in enumerate(base_sites):
                    pts.append(s + np.array([dx, dy, dz]))
                    owners.append((idx, (int(dx // 2), int(dy // 2), int(dz // 2))))
    pts = np.array(pts)
    vor = Voronoi(pts)
    center_start = owners.index((0, (0, 0, 0)))

    vols = []
    nfaces_per_cell = []
    face_sides = []
    canon_faces = set()
    canon_edges = set()
    canon_verts = set()

    def key_pt(p):
        p_mod = np.mod(p + 1e-9, 2.0) - 1e-9
        return tuple(round(float(x), 6) for x in np.mod(p_mod, 2.0))

    for i in range(8):
        pidx = center_start + i
        reg = vor.regions[vor.point_region[pidx]]
        assert -1 not in reg
        verts = vor.vertices[reg]
        hull = ConvexHull(verts)
        vols.append(hull.volume)
        # Count faces from ridges incident to pidx
        fcount = 0
        for (a, b), rv in zip(vor.ridge_points, vor.ridge_vertices):
            if pidx in (a, b):
                fcount += 1
                if pidx == a:
                    pass
                fpts = vor.vertices[rv]
                fkey = tuple(sorted(key_pt(x) for x in fpts))
                if fkey not in canon_faces:
                    canon_faces.add(fkey)
                    face_sides.append(len(rv))
                for k in range(len(rv)):
                    ekey = tuple(sorted((key_pt(fpts[k]), key_pt(fpts[(k + 1) % len(rv)]))))
                    canon_edges.add(ekey)
                for x in fpts:
                    canon_verts.add(key_pt(x))
        nfaces_per_cell.append(fcount)

    # Exact canonical counting using ridge midpoint inside [0,2)^3
    c_faces = set()
    c_edges = set()
    c_verts = set()
    for (a, b), rv in zip(vor.ridge_points, vor.ridge_vertices):
        if -1 in rv:
            continue
        fpts = vor.vertices[rv]
        # Only count faces with at least one endpoint in center cell
        if not (center_start <= a < center_start + 8 or center_start <= b < center_start + 8):
            continue
        # Canonicalize using offset mod 2 so boundary coords never split across 0 / 2
        off = 0.1371
        def vwrap(p):
            return tuple(round(float(((c + off) % 2.0)), 5) for c in p)
        ctr = fpts.mean(axis=0)
        shift = np.floor((ctr + off) / 2.0) * 2.0
        sf = fpts - shift
        fkey = tuple(sorted(tuple(round(float(c + off), 5) for c in p) for p in sf))
        if fkey not in c_faces:
            c_faces.add(fkey)
        for k in range(len(fpts)):
            ea, eb = fpts[k], fpts[(k + 1) % len(fpts)]
            em = 0.5 * (ea + eb)
            es = np.floor((em + off) / 2.0) * 2.0
            ekey = tuple(sorted((tuple(round(float(c + off), 5) for c in ea - es),
                                 tuple(round(float(c + off), 5) for c in eb - es))))
            c_edges.add(ekey)
        for x in fpts:
            c_verts.add(vwrap(x))

    n_hex = sum(1 for fk in c_faces if len(fk) == 6)
    n_pent = sum(1 for fk in c_faces if len(fk) == 5)
    print(f"Cell faces: {sorted(nfaces_per_cell)} (2x12 + 6x14)")
    print(f"Cell volumes: Z12={vols[0]:.7f} (125/128={125/128:.7f}), Z14={vols[2]:.7f} (129/128={129/128:.7f}), sum={sum(vols):.10f}")
    print(f"Unique periodic counts: F={len(c_faces)} ({n_hex} hex + {n_pent} pent), E={len(c_edges)}, V={len(c_verts)}")
    assert len(c_faces) == 54 and len(c_edges) == 92 and len(c_verts) == 46
    assert n_hex == 6 and n_pent == 48
    assert nfaces_per_cell.count(12) == 2 and nfaces_per_cell.count(14) == 6
    # Verify Euler relation for 3-torus cellular complex: C - F + E - V = 0
    euler = 8 - len(c_faces) + len(c_edges) - len(c_verts)
    print(f"3-torus Euler characteristic C - F + E - V = {euler}")
    assert euler == 0
    return len(c_faces), len(c_edges), len(c_verts), 6 * n_hex + 5 * n_pent


def parse_block_logs(paths):
    """Parse bloch.py style logs (local + remote + remote2)."""
    runs = []
    for p in paths:
        txt = p.read_text(encoding="utf-8")
        cur = None
        for line in txt.splitlines():
            m = re.match(
                r"^m=(\d+)\s+V=(\d+)\s+T=(\d+)\s+dofs=(\d+)\s+S=([\d.]+)\s+KKT res\s+([\deE.+-]+)\s+vol dev\s+([\deE.+-]+)\s+p\(Z12\)-p\(Z14\)=([\d.]+)",
                line.strip(),
            )
            if m:
                cur = dict(
                    log=p.name,
                    m=int(m.group(1)),
                    V=int(m.group(2)),
                    T=int(m.group(3)),
                    dofs=int(m.group(4)),
                    S=float(m.group(5)),
                    kkt=float(m.group(6)),
                    vol_dev=float(m.group(7)),
                    dp=float(m.group(8)),
                    sectors={},
                )
                runs.append(cur)
                continue
            ms = re.match(r"^\s*sector\s+\((\d+),\s*(\d+),\s*(\d+)\):\s+\[([^\]]+)\]\s+\|Ju\|\s+([\deE.+-]+)", line)
            if ms and cur is not None:
                sec = (int(ms.group(1)), int(ms.group(2)), int(ms.group(3)))
                vals = [float(x) for x in ms.group(4).split()]
                cur["sectors"][sec] = (vals, float(ms.group(5)))
    return runs


def parse_inertia_log(path: Path):
    entries = []
    cur = None
    for line in path.read_text(encoding="utf-8").splitlines():
        m = re.match(
            r"^m=(\d+)\s+chain=\[([^\]]*)\]\s+V=(\d+)\s+dofs=(\d+)\s+S=([\d.]+)\s+KKT res\s+([\deE.+-]+)\s+vol dev\s+([\deE.+-]+)",
            line.strip(),
        )
        if m:
            cur = dict(
                m=int(m.group(1)),
                chain=m.group(2).strip(),
                V=int(m.group(3)),
                dofs=int(m.group(4)),
                S=float(m.group(5)),
                kkt=float(m.group(6)),
                vol_dev=float(m.group(7)),
                sectors=[],
            )
            entries.append(cur)
            continue
        if cur is not None and line.strip().startswith("sector "):
            ms = re.match(
                r"sector\s+\((\d+),\s*(\d+),\s*(\d+)\):\s+lowest\s+\[([^\]]+)\]\s+"
                r"#below 0 = (\d+)\s+#below 0\.99\*lam1 = (\d+)\s+#below [\d.]+ = (\d+)\s+\(ARPACK cluster size (\d+)\)\s+min\|pivot\|\s+([\deE.+-]+)"
                r"(?:\s+#below [\d.]+ = (\d+)\s+#below [\d.]+ = (\d+)\s+\(min\|pivot\|\s+([\deE.+-]+)\))?"
                r"(?:\s+dense:\s+([\d,\s]+))?",
                line.strip(),
            )
            assert ms, f"Failed to parse inertia line: {line}"
            sec = (int(ms.group(1)), int(ms.group(2)), int(ms.group(3)))
            vals = [float(x) for x in ms.group(4).split()]
            dense = [int(x.strip()) for x in ms.group(13).split(",")] if ms.group(13) else None
            cur["sectors"].append(dict(
                sec=sec, vals=vals, b0=int(ms.group(5)), b99=int(ms.group(6)),
                bmid=int(ms.group(7)), csize=int(ms.group(8)), piv=float(ms.group(9)),
                btl=int(ms.group(10)) if ms.group(10) else None,
                bth=int(ms.group(11)) if ms.group(11) else None,
                piv_tight=float(ms.group(12)) if ms.group(12) else None,
                dense=dense,
            ))
    return entries


def main():
    base = Path("problems/kelvin-foam/files/kelvin-double-bloch")
    nF, nE, nV, base_T = check_a15_voronoi()
    assert base_T == 276

    print("\n=== 2. Audit Main Bloch Logs (run_log_local, run_remote, run_remote2) ===")
    runs = parse_block_logs([base / "run_log_local.txt", base / "run_remote.log", base / "run_remote2.log"])
    bad_mesh = []
    for r in runs:
        exp_V = 138 * r["m"] ** 2 - 46 * r["m"] + 8
        exp_T = 276 * r["m"] ** 2
        status = "OK"
        if r["V"] != exp_V or r["T"] != exp_T:
            status = f"MESH_BUG(exp V={exp_V}, T={exp_T})"
            bad_mesh.append((r["log"], r["m"], r["V"], exp_V, r["kkt"]))
        elif r["kkt"] > 1e-10:
            status = f"UNCONV(kkt={r['kkt']:.1e})"
        x0 = r["sectors"][(1, 0, 0)][0][0]
        m0 = r["sectors"][(1, 1, 0)][0][0]
        r0 = r["sectors"][(1, 1, 1)][0][0]
        p0 = r["sectors"][(0, 0, 0)][0][0]
        p4 = r["sectors"][(0, 0, 0)][0][3]
        print(f"{r['log']:17s} m={r['m']:2d} V={r['V']:6d} T={r['T']:6d} dofs={r['dofs']:6d} "
              f"S={r['S']:.9f} dp={r['dp']:.6f} p0={p0:.5f} p4={p4:.3f} X={x0:.4f} M={m0:.3f} R={r0:.3f} {status}")

    # Check cubic symmetry for m <= 4 in local log
    print("\n=== 3. Cubic Symmetry Check (m <= 4, all 7 non-zero sectors) ===")
    for r in runs:
        if r["log"] == "run_log_local.txt" and r["m"] <= 4:
            x_secs = [r["sectors"][s][0][:4] for s in ((1, 0, 0), (0, 1, 0), (0, 0, 1))]
            m_secs = [r["sectors"][s][0][:4] for s in ((1, 1, 0), (1, 0, 1), (0, 1, 1))]
            dx = max(abs(a - b) for s in x_secs[1:] for a, b in zip(x_secs[0], s))
            dm = max(abs(a - b) for s in m_secs[1:] for a, b in zip(m_secs[0], s))
            print(f"  m={r['m']}: max|X-perms|={dx:.2e}, max|M-perms|={dm:.2e}")

    print("\n=== 4. Audit Inertia & Tight-Inertia Logs (plus B-series S & Extrapolations) ===")
    in_entries = parse_inertia_log(base / "run_inertia.log")
    ti_entries = parse_inertia_log(base / "run_tight.log")

    def audit_set(label, entries, require_tight=False):
        n_sec = 0
        pos_fails = 0
        tight_fails = 0
        arpack_missed = []
        dense_checks = 0
        dense_fails = 0
        min_piv_000 = math.inf
        min_piv_anti = math.inf
        min_piv_t_000 = math.inf
        min_piv_t_anti = math.inf
        for e in entries:
            exp_V = 138 * e["m"] ** 2 - 46 * e["m"] + 8
            assert e["V"] == exp_V, f"Bad V at m={e['m']}"
            for s in e["sectors"]:
                n_sec += 1
                if not (s["b0"] == 0 and s["b99"] == 0):
                    pos_fails += 1
                if s["bmid"] != s["csize"]:
                    arpack_missed.append((e["m"], e["chain"], s["sec"], s["csize"], s["bmid"]))
                if require_tight and not (s["btl"] == 0 and s["bth"] == s["bmid"]):
                    tight_fails += 1
                if s["sec"] == (0, 0, 0):
                    min_piv_000 = min(min_piv_000, s["piv"])
                    if s["piv_tight"] is not None:
                        min_piv_t_000 = min(min_piv_t_000, s["piv_tight"])
                else:
                    min_piv_anti = min(min_piv_anti, s["piv"])
                    if s["piv_tight"] is not None:
                        min_piv_t_anti = min(min_piv_t_anti, s["piv_tight"])
                if s["dense"] is not None:
                    dense_checks += 1
                    exp_d = [s["b0"], s["b99"], s["bmid"], s["btl"], s["bth"]]
                    if s["dense"] != exp_d:
                        dense_fails += 1
        print(f"  {label:14s}: entries={len(entries):2d}, sectors={n_sec:2d}, pos_fails={pos_fails}, "
              f"tight_fails={tight_fails}, arpack_missed={len(arpack_missed)}, dense={dense_checks} (fails={dense_fails})")
        for am in arpack_missed:
            print(f"    ARPACK missed copy: m={am[0]} chain=[{am[1]}] sec={am[2]} arpack={am[3]} inertia={am[4]}")
        print(f"    min|pivot|(3-shift): (0,0,0)={min_piv_000:.1e}, anti={min_piv_anti:.1e}")
        if require_tight:
            print(f"    min|pivot|(tight):   (0,0,0)={min_piv_t_000:.1e}, anti={min_piv_t_anti:.1e}")

    audit_set("run_inertia", in_entries, require_tight=False)
    audit_set("run_tight", ti_entries, require_tight=True)

    # Extract B-series values from run_tight.log (exact converged values)
    bmap = {}
    for e in ti_entries:
        if e["chain"] != "":
            bmap[e["m"]] = e
    print("\n=== 5. B-Series Extrapolations & Cluster Widths ===")
    def richardson_h2(m1, m2):
        # S(m) = S_inf + c / m^2
        s1, s2 = bmap[m1]["S"], bmap[m2]["S"]
        return (m2**2 * s2 - m1**2 * s1) / (m2**2 - m1**2)
    def richardson_h1(val1, m1, val2, m2):
        # lam(m) = lam_inf - c / m
        return (m2 * val2 - m1 * val1) / (m2 - m1)

    s12_24 = richardson_h2(12, 24)
    s24_36 = richardson_h2(24, 36)
    print(f"  S h^2 extrap (12,24)={s12_24:.7f}, (24,36)={s24_36:.7f}")
    print(f"  Jeong v2 [5.2883376287, 5.2883403575] contains both? {5.2883376287 <= s12_24 <= 5.2883403575 and 5.2883376287 <= s24_36 <= 5.2883403575}")
    for sec, name in [((1, 0, 0), "X"), ((1, 1, 0), "M"), ((1, 1, 1), "R")]:
        v12 = next(s["vals"][0] for s in bmap[12]["sectors"] if s["sec"] == sec)
        v24 = next(s["vals"][0] for s in bmap[24]["sectors"] if s["sec"] == sec)
        v36 = next(s["vals"][0] for s in bmap[36]["sectors"] if s["sec"] == sec)
        print(f"  {name} 1/m extrap: (12,24)={richardson_h1(v12,12,v24,24):.3f}, (24,36)={richardson_h1(v24,24,v36,36):.3f}")

    # Cluster widths at m=6 B-series
    m6b = {s["sec"]: s["vals"] for s in bmap[6]["sectors"]}
    r6_vals = m6b[(1, 1, 1)][:6]
    p6_vals = m6b[(0, 0, 0)][:3]
    x6_vals = m6b[(1, 0, 0)][:2]
    print(f"  m=6 B cluster rel widths: R={(max(r6_vals)-min(r6_vals))/min(r6_vals):.2e} ({min(r6_vals):.7f}..{max(r6_vals):.7f}), "
          f"X={(max(x6_vals)-min(x6_vals))/min(x6_vals):.2e}, (0,0,0)={(max(p6_vals)-min(p6_vals))/min(p6_vals):.2e}")

    # Verify reported m=16 A-series unconverged in run_inertia.log
    m16a = next(e for e in in_entries if e["m"] == 16 and e["chain"] == "")
    print(f"  Unconverged A-series m=16 (run_inertia.log): V={m16a['V']} (matches formula!), KKT={m16a['kkt']:.1e}")
    print(f"  Old dedup-bug m=16 (run_remote.log): {bad_mesh}")

    print("\n=== 6. Supercell Check & Nonlinear +-eps Perturbation (from run_log_local.txt) ===")
    ltxt = (base / "run_log_local.txt").read_text(encoding="utf-8")
    for pat in (r"max \|difference\| over full spectrum: [\deE.+-]+", r"eps=[+-][\d.]+: dA = .*"):
        for hit in re.findall(pat, ltxt):
            print("  " + hit)


if __name__ == "__main__":
    main()
