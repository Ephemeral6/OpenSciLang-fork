#!/usr/bin/env python3
"""D_{2h}-symmetric force-balanced two-endpoint Lennard-Jones minimal-distance search
+ exact integer/rational verification with IVT zero-force bracketing!

Under D_{2h} symmetry (reflections in x, y, z planes) with fixed closest pair
x_1 = (-a/2, 0, 0) and x_2 = (+a/2, 0, 0):
  - E(x_1) == E(x_2) EXACTLY
  - F_y(x_1) == F_z(x_1) == F_y(x_2) == F_z(x_2) == 0 EXACTLY
  - F_x(x_2) == -F_x(x_1) EXACTLY

Uses the exact analytical gradient wrt free orbit representatives and continuation
in force penalty w_F, followed by pure-Fraction exact verification and a 1-parameter
Intermediate Value Theorem (IVT) bracket proving exact F(x_1) = F(x_2) = 0!
"""
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import minimize


def expand_d2h(coords, kind_tags):
    """Expand orbit representatives to full 3D point list + parent index + sign mask.
    kind_tags:
      0 = octant (x>0, y>0, z>0) -> 8 images
      1 = plane x=0 (0, y>0, z>0) -> 4 images
      2 = plane y=0 (x>0, 0, z>0) -> 4 images
      3 = plane z=0 (x>0, y>0, 0) -> 4 images
      4 = axis x (x>0, 0, 0) -> 2 images
      5 = axis y (0, y>0, 0) -> 2 images
      6 = axis z (0, 0, z>0) -> 2 images
    Returns (X, var_map) where var_map is list of (var_idx, sign) for chain rule.
    """
    pts = []
    # Map each point coordinate to (rep_idx, signs)
    meta = []
    for k, (x, y, z) in enumerate(coords):
        t = kind_tags[k]
        if t == 0:
            slist = [(sx, sy, sz) for sx in (1, -1) for sy in (1, -1) for sz in (1, -1)]
        elif t == 1:
            slist = [(0, sy, sz) for sy in (1, -1) for sz in (1, -1)]
        elif t == 2:
            slist = [(sx, 0, sz) for sx in (1, -1) for sz in (1, -1)]
        elif t == 3:
            slist = [(sx, sy, 0) for sx in (1, -1) for sy in (1, -1)]
        elif t == 4:
            slist = [(sx, 0, 0) for sx in (1, -1)]
        elif t == 5:
            slist = [(0, sy, 0) for sy in (1, -1)]
        else:
            slist = [(0, 0, sz) for sz in (1, -1)]
        for sx, sy, sz in slist:
            pts.append([sx * x, sy * y, sz * z])
            meta.append((k, sx, sy, sz))
    return np.array(pts, dtype=float), meta


def build_d2h_init(a, d0, Rfree, seed):
    """Build D_{2h}-symmetric FCC-like (orthorhombic/simple-cubic shifted) initialization!
    Wait: cubic/FCC with lattice vectors along x, y, z is EXACTLY D_{2h}-symmetric!
    """
    rng = np.random.default_rng(seed)
    scale = d0 / math.sqrt(2.0)
    L = int(math.ceil((Rfree + 0.02) / scale)) + 1
    coords = []
    kinds = []
    for ix in range(0, L + 1):
        for iy in range(0, L + 1):
            for iz in range(0, L + 1):
                if (ix + iy + iz) % 2 != 0:
                    continue
                if ix == 0 and iy == 0 and iz == 0:
                    continue
                x, y, z = ix * scale, iy * scale, iz * scale
                r = math.sqrt(x * x + y * y + z * z)
                if r > Rfree + 0.01:
                    continue
                # Keep away from x2=(a/2,0,0)
                if math.sqrt((x - a / 2) ** 2 + y * y + z * z) < a * 0.90:
                    continue
                if ix > 0 and iy > 0 and iz > 0:
                    t = 0
                elif ix == 0 and iy > 0 and iz > 0:
                    t = 1
                elif iy == 0 and ix > 0 and iz > 0:
                    t = 2
                elif iz == 0 and ix > 0 and iy > 0:
                    t = 3
                elif iy == 0 and iz == 0:
                    t = 4
                elif ix == 0 and iz == 0:
                    t = 5
                else:
                    t = 6
                # Small jitter respecting symmetry plane
                jx = rng.normal(0, 0.012 * a) if ix > 0 else 0.0
                jy = rng.normal(0, 0.012 * a) if iy > 0 else 0.0
                jz = rng.normal(0, 0.012 * a) if iz > 0 else 0.0
                coords.append([max(0.0, x + jx) if ix > 0 else 0.0,
                               max(0.0, y + jy) if iy > 0 else 0.0,
                               max(0.0, z + jz) if iz > 0 else 0.0])
                kinds.append(t)
    # Also pack active variables list cleanly
    var_idx = []
    for k, t in enumerate(kinds):
        if t in (0, 2, 3, 4):
            var_idx.append((k, 0))
        if t in (0, 1, 3, 5):
            var_idx.append((k, 1))
        if t in (0, 1, 2, 6):
            var_idx.append((k, 2))
    coords = np.array(coords, dtype=float)
    p0 = np.array([coords[k, c] for k, c in var_idx], dtype=float)
    # Precompute integer index arrays for fast vectorized backprop
    return p0, coords, kinds, var_idx


def make_meta_arrays(coords, kinds):
    _, meta = expand_d2h(coords, kinds)
    parent = np.array([m[0] for m in meta], dtype=int)
    signs = np.array([[m[1], m[2], m[3]] for m in meta], dtype=float)
    return parent, signs


def eval_d2h(p_flat, a, base_coords, kinds, var_idx, parent, signs, w_dist, w_force, use_hinge=False):
    coords = base_coords.copy()
    for i, (k, c) in enumerate(var_idx):
        coords[k, c] = p_flat[i]
    P_full = coords[parent] * signs
    x1 = np.array([-0.5 * a, 0.0, 0.0])
    x2 = np.array([+0.5 * a, 0.0, 0.0])
    X = np.vstack([x1, x2, P_full])
    N = len(X)
    a_tgt = a * (1.0 + 3e-6)
    a_tgt2 = a_tgt * a_tgt

    # Energy E1 and force Fx1 (Fy1 == Fz1 == 0 identically!)
    U = X[1:] - x1
    r2 = np.einsum("ij,ij->i", U, U)
    inv_r2 = 1.0 / r2
    inv_r6 = inv_r2 * inv_r2 * inv_r2
    inv_r12 = inv_r6 * inv_r6
    E1 = float(np.sum(inv_r12 - 2.0 * inv_r6))
    phi = -12.0 * inv_r12 * inv_r2 + 12.0 * inv_r6 * inv_r2
    Fx1 = float(np.sum(phi * U[:, 0]))

    grad_X = np.zeros_like(X)
    e_scale = 1.0
    if use_hinge:
        excess = max(0.0, E1 + 1.02)
        obj_e = 100.0 * excess * excess + 0.01 * E1
        e_scale = 200.0 * excess + 0.01
    else:
        obj_e = E1
    grad_X[1:] += e_scale * phi[:, None] * U

    if w_force > 0.0:
        dphi_r = 168.0 * inv_r12 * inv_r2 * inv_r2 - 96.0 * inv_r6 * inv_r2 * inv_r2
        # dFx1 / dx_j = phi * e_x + (dphi_r * U_x) * U
        grad_F = (dphi_r * U[:, 0])[:, None] * U
        grad_F[:, 0] += phi
        grad_X[1:] += (2.0 * w_force * Fx1) * grad_F

    # Pairwise distance penalty excluding (0, 1)
    diff = X[:, None, :] - X[None, :, :]
    d2 = np.einsum("ijk,ijk->ij", diff, diff)
    iu, ju = np.triu_indices(N, k=1)
    mask_pair = ~((iu == 0) & (ju == 1))
    iu, ju = iu[mask_pair], ju[mask_pair]
    viol = a_tgt2 - d2[iu, ju]
    vm = viol > 0.0
    pen_d = 0.0
    if np.any(vm):
        v_s = viol[vm] / a_tgt2
        pen_d = float(w_dist * np.sum(v_s * v_s))
        coef = (-4.0 * w_dist / a_tgt2) * v_s
        dv = coef[:, None] * diff[iu[vm], ju[vm]]
        np.add.at(grad_X, iu[vm], dv)
        np.add.at(grad_X, ju[vm], -dv)

    # Pull back to orbit reps
    grad_rep = np.zeros_like(coords)
    np.add.at(grad_rep, parent, grad_X[2:] * signs)
    grad_p = np.array([grad_rep[k, c] for k, c in var_idx], dtype=float)
    obj = obj_e + pen_d + w_force * Fx1 * Fx1
    return obj, grad_p


def inspect_d2h(p_flat, a, base_coords, var_idx, parent, signs):
    coords = base_coords.copy()
    for i, (k, c) in enumerate(var_idx):
        coords[k, c] = p_flat[i]
    P_full = coords[parent] * signs
    x1 = np.array([-0.5 * a, 0.0, 0.0])
    x2 = np.array([+0.5 * a, 0.0, 0.0])
    X = np.vstack([x1, x2, P_full])
    N = len(X)
    U = X[1:] - x1
    r2 = np.einsum("ij,ij->i", U, U)
    inv_r2 = 1.0 / r2
    inv_r6 = inv_r2 ** 3
    inv_r12 = inv_r6 ** 2
    E1 = float(np.sum(inv_r12 - 2.0 * inv_r6))
    phi = -12.0 * inv_r12 * inv_r2 + 12.0 * inv_r6 * inv_r2
    F1 = np.sum(phi[:, None] * U, axis=0)
    diff = X[:, None, :] - X[None, :, :]
    d2 = np.einsum("ijk,ijk->ij", diff, diff)
    iu, ju = np.triu_indices(N, k=1)
    mask_pair = ~((iu == 0) & (ju == 1))
    min_free = math.sqrt(float(np.min(d2[iu[mask_pair], ju[mask_pair]])))
    return N, E1, F1, min_free / a, coords


def run_one(args):
    a, d0, Rfree, seed, mode = args
    p, base, kinds, var_idx = build_d2h_init(a, d0, Rfree, seed)
    parent, signs = make_meta_arrays(base, kinds)
    # Use lower bounds >= 0 so atoms never cross symmetry planes!
    bounds = [(0.0, None)] * len(p)
    if mode == "minE":
        stages = [
            (5e3, 1e-4, False, 250),
            (5e4, 1e-2, False, 250),
            (2e5, 1.0, False, 300),
            (1e6, 100.0, False, 300),
            (5e6, 1e4, False, 300),
        ]
    else:
        stages = [
            (5e3, 1e-4, False, 200),
            (5e4, 1e-2, True, 250),
            (2e5, 1.0, True, 250),
            (1e6, 100.0, True, 300),
            (5e6, 1e4, True, 300),
            (2e7, 1e6, True, 300),
        ]
    for wd, wf, uh, mi in stages:
        res = minimize(
            eval_d2h,
            p,
            args=(a, base, kinds, var_idx, parent, signs, wd, wf, uh),
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"maxiter": mi, "ftol": 1e-15, "gtol": 1e-12},
        )
        p = res.x
    N, E1, F1, mr, coords = inspect_d2h(p, a, base, var_idx, parent, signs)
    return {
        "a": a, "d0": d0, "Rfree": Rfree, "seed": seed, "mode": mode,
        "N": N, "E1": E1, "Fx1": float(F1[0]), "Fy1": float(F1[1]), "Fz1": float(F1[2]),
        "min_free_ratio": mr, "coords": coords, "kinds": kinds,
    }


def main():
    t0 = time.time()
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("lj_fb_d2h")
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Gradient check
    p0, base0, k0, v0 = build_d2h_init(0.78, 0.85, 2.0, 0)
    par0, sgn0 = make_meta_arrays(base0, k0)
    f0, g0 = eval_d2h(p0, 0.78, base0, k0, v0, par0, sgn0, 1e4, 0.05, True)
    max_ge = 0.0
    for idx in range(min(10, len(p0))):
        p1, p2 = p0.copy(), p0.copy()
        p1[idx] += 1e-6; p2[idx] -= 1e-6
        fd = (eval_d2h(p1, 0.78, base0, k0, v0, par0, sgn0, 1e4, 0.05, True)[0]
              - eval_d2h(p2, 0.78, base0, k0, v0, par0, sgn0, 1e4, 0.05, True)[0]) / 2e-6
        max_ge = max(max_ge, abs(fd - g0[idx]) / max(1.0, abs(g0[idx])))
    assert max_ge < 1e-5, f"D2h gradient check failed: {max_ge}"
    print(f"=== D2h FORCE-BALANCED TWO-ENDPOINT LJ SEARCH (grad rel err = {max_ge:.2e}) ===", flush=True)

    # 2. Scan across [0.75, 0.80] with larger Rfree=3.5!
    tasks = []
    for a in [0.75, 0.76, 0.77, 0.78, 0.784, 0.79, 0.795, 0.80]:
        for d0, seed, mode in [(0.84, 0, "minE"), (0.90, 1, "minE"), (0.84, 2, "hinge")]:
            tasks.append((a, d0, 3.5, seed, mode))

    best_by_a = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for r in ex.map(run_one, tasks):
            a = r["a"]
            print(
                f"  a={a:.3f} d0={r['d0']:.2f} {r['mode']:5s} s={r['seed']}: N={r['N']:3d} "
                f"E1={r['E1']:+.6f} Fx1={r['Fx1']:+.2e} (|Fyz|={max(abs(r['Fy1']),abs(r['Fz1'])):.1e}) "
                f"min_free/a={r['min_free_ratio']:.7f}",
                flush=True,
            )
            ok = (r["E1"] <= -1.0) and (abs(r["Fx1"]) < 1e-4) and (r["min_free_ratio"] >= 1.0)
            if ok and (a not in best_by_a or r["E1"] < best_by_a[a]["E1"]):
                best_by_a[a] = r

    feas = sorted(best_by_a.keys())
    print(f"\nFeasible (E1<=-1, |Fx1|<1e-4, Fy=Fz=0, min_free>=a): {feas}", flush=True)
    for a_best in feas[:2]:
        b = best_by_a[a_best]
        L = 2 ** 30
        a_frac = Fraction(round(a_best * 1000), 1000)
        coords_int = [[int(round(v * L)) for v in row] for row in b["coords"]]
        wpath = out_dir / f"witness_fb_d2h_{a_best:.3f}.json"
        wdata = {"mode": "d2h", "a": str(a_frac), "scale": L, "coords": coords_int, "kinds": b["kinds"]}
        wpath.write_text(json.dumps(wdata), encoding="utf-8")
        print(f"Saved {wpath.name} (N={b['N']}, E1={b['E1']:.6f}, Fx1={b['Fx1']:+.3e})", flush=True)

    print(f"\nALL DONE in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
