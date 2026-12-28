#!/usr/bin/env python3
"""Search and exact rational verification for the two-endpoint Lennard-Jones
minimal-distance limit: finite configurations X with min_{i!=j} |x_i - x_j| = a
(attained at x1 = (-a/2, 0, 0), x2 = (+a/2, 0, 0)) satisfying BOTH
  E1 = sum_{j!=1} V(|x_j - x1|) <= -1   AND   E2 = sum_{j!=2} V(|x_j - x2|) <= -1
where V(r) = r^-12 - 2 r^-6.

Usage:
  python lj_two_endpoint_search.py scan
  python lj_two_endpoint_search.py check witness.json
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy.optimize import minimize


def build_symmetric_init(a, d0, Rfree, seed):
    """Build mirror-symmetric (x -> -x) FCC-based initial cloud outside x1, x2."""
    rng = np.random.default_rng(seed)
    n = int(Rfree / d0 * 1.5) + 2
    idx = np.arange(-n, n + 1)
    I, J, K = np.meshgrid(idx, idx, idx, indexing="ij")
    P = np.stack([I, J, K], -1).reshape(-1, 3)
    P = P[(P.sum(1) % 2) == 0] * (d0 / math.sqrt(2.0))
    # Shift by small random offset in (y, z) while keeping x=0 plane cleanly populated
    P = P[np.linalg.norm(P, axis=1) < Rfree]
    # Keep strictly positive x half-space (mirror copies generated automatically)
    P_pos = P[P[:, 0] > 0.25 * a].copy()
    # Add small symmetric perturbation
    P_pos += rng.normal(scale=0.025, size=P_pos.shape)
    P_pos[:, 0] = np.maximum(P_pos[:, 0], 0.501 * a)
    # Remove points too close to x2 = (a/2, 0, 0)
    x2 = np.array([0.5 * a, 0.0, 0.0])
    P_pos = P_pos[np.linalg.norm(P_pos - x2, axis=1) > 0.6 * a]

    # Plane points x = 0 (2D triangular/square layer from slice |x| <= 0.25*a)
    P_mid = P[np.abs(P[:, 0]) <= 0.25 * a].copy()
    P_mid[:, 0] = 0.0
    P_mid[:, 1:] += rng.normal(scale=0.025, size=(len(P_mid), 2))
    P_mid = P_mid[np.linalg.norm(P_mid - x2, axis=1) > 0.6 * a]
    # Deduplicate close plane points
    keep = []
    for p in P_mid:
        if all(np.linalg.norm(p - q) > 0.5 * a for q in keep):
            keep.append(p)
    P_mid = np.array(keep) if keep else np.zeros((0, 3))
    return P_pos, P_mid


def optimize_symmetric(a, d0, Rfree, seed, maxiter=900):
    """Mirror-symmetric optimization: E1 == E2 identically."""
    P_pos, P_mid = build_symmetric_init(a, d0, Rfree, seed)
    np_ = len(P_pos)
    nm = len(P_mid)
    x1 = np.array([-0.5 * a, 0.0, 0.0])
    x2 = np.array([0.5 * a, 0.0, 0.0])

    # Parameter vector: [P_pos (3*np_), P_mid_yz (2*nm)]
    z0 = np.concatenate([P_pos.ravel(), P_mid[:, 1:].ravel()])

    def unpack(z):
        pos = z[: 3 * np_].reshape(np_, 3)
        mid = np.zeros((nm, 3))
        if nm:
            mid[:, 1:] = z[3 * np_ :].reshape(nm, 2)
        neg = pos.copy()
        neg[:, 0] = -neg[:, 0]
        # Full free points: [pos (0..np_-1), neg (np_..2*np_-1), mid (2*np_..2*np_+nm-1)]
        X = np.vstack([pos, neg, mid]) if nm else np.vstack([pos, neg])
        return pos, mid, X

    def obj_and_grad(z, kappa, tgt):
        pos, mid, X = unpack(z)
        M = len(X)
        # Energy at x1 = (-a/2, 0, 0) (equals E2 by mirror symmetry!)
        dx1 = X - x1
        r2 = np.sum(dx1 * dx1, axis=1)
        inv_r2 = 1.0 / r2
        inv_r6 = inv_r2 * inv_r2 * inv_r2
        inv_r12 = inv_r6 * inv_r6
        e = float(np.sum(inv_r12 - 2.0 * inv_r6))
        # d(r^-12 - 2r^-6)/dr^2 = -6 r^-14 + 6 r^-8
        gX = (2.0 * (-6.0 * inv_r12 * inv_r2 + 6.0 * inv_r6 * inv_r2))[:, None] * dx1

        # Pairwise separation penalty among all free points X
        D = X[:, None, :] - X[None, :, :]
        d2 = np.sum(D * D, axis=-1)
        np.fill_diagonal(d2, 1e9)
        v = np.maximum(0.0, tgt * tgt - d2)
        e += kappa * 0.5 * float(np.sum(v * v))
        gX += kappa * (-4.0) * np.sum(v[:, :, None] * D, axis=1)

        # Separation penalty vs x1 and x2 (already symmetric, penalize both!)
        for c in (x1, x2):
            Y = X - c
            y2 = np.sum(Y * Y, axis=1)
            w = np.maximum(0.0, tgt * tgt - y2)
            e += kappa * float(np.sum(w * w))
            gX += kappa * (-4.0) * w[:, None] * Y

        # Chain rule back to independent parameters (pos, mid_yz)
        g_pos = gX[:np_].copy()
        g_neg = gX[np_ : 2 * np_]
        g_pos[:, 0] -= g_neg[:, 0]
        g_pos[:, 1:] += g_neg[:, 1:]
        if nm:
            g_mid_yz = gX[2 * np_ :, 1:]
            grad = np.concatenate([g_pos.ravel(), g_mid_yz.ravel()])
        else:
            grad = g_pos.ravel()
        return e, grad

    z = z0
    for kappa in [1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7]:
        res = minimize(
            obj_and_grad,
            z,
            args=(kappa, a * (1.0 + 3e-6)),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": maxiter, "maxcor": 25},
        )
        z = res.x

    pos, mid, X = unpack(z)
    # Compute float E1, E2 including x1-x2 interaction V(a)
    va = a**-12 - 2.0 * a**-6
    r1 = np.linalg.norm(X - x1, axis=1)
    r2 = np.linalg.norm(X - x2, axis=1)
    e1 = float(np.sum(r1**-12 - 2.0 * r1**-6)) + va
    e2 = float(np.sum(r2**-12 - 2.0 * r2**-6)) + va
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=-1)
    np.fill_diagonal(D, 9.0)
    min_ratio = min(float(D.min()), float(r1.min()), float(r2.min())) / a
    return {
        "mode": "symmetric",
        "a": a,
        "d0": d0,
        "Rfree": Rfree,
        "seed": seed,
        "n_total": 2 + len(X),
        "n_pos": np_,
        "n_mid": nm,
        "e1": e1,
        "e2": e2,
        "min_free_ratio": min_ratio,
        "pos": pos,
        "mid": mid,
    }


def optimize_asymmetric(a, d0, Rfree, seed, maxiter=900):
    """Unconstrained asymmetric optimization minimizing log-sum-exp(E1, E2)."""
    pos0, mid0 = build_symmetric_init(a, d0, Rfree, seed)
    rng = np.random.default_rng(seed + 1000)
    neg0 = pos0.copy()
    neg0[:, 0] = -neg0[:, 0]
    X0 = np.vstack([pos0, neg0, mid0]) if len(mid0) else np.vstack([pos0, neg0])
    X0 += rng.normal(scale=0.01, size=X0.shape)
    m = len(X0)
    x1 = np.array([-0.5 * a, 0.0, 0.0])
    x2 = np.array([0.5 * a, 0.0, 0.0])

    def obj_and_grad(z, kappa, tgt, beta_lse):
        X = z.reshape(m, 3)
        dx1 = X - x1
        dx2 = X - x2
        r1_2 = np.sum(dx1 * dx1, axis=1)
        r2_2 = np.sum(dx2 * dx2, axis=1)
        i1_2, i2_2 = 1.0 / r1_2, 1.0 / r2_2
        i1_6, i2_6 = i1_2**3, i2_2**3
        i1_12, i2_12 = i1_6**2, i2_6**2
        e1 = float(np.sum(i1_12 - 2.0 * i1_6))
        e2 = float(np.sum(i2_12 - 2.0 * i2_6))
        g1 = (2.0 * (-6.0 * i1_12 * i1_2 + 6.0 * i1_6 * i1_2))[:, None] * dx1
        g2 = (2.0 * (-6.0 * i2_12 * i2_2 + 6.0 * i2_6 * i2_2))[:, None] * dx2

        # Smooth max: (1/beta) * log(exp(beta*e1) + exp(beta*e2))
        mx = max(e1, e2)
        w1 = math.exp(beta_lse * (e1 - mx))
        w2 = math.exp(beta_lse * (e2 - mx))
        s = w1 + w2
        w1 /= s
        w2 /= s
        e = mx + math.log(s) / beta_lse
        gX = w1 * g1 + w2 * g2

        D = X[:, None, :] - X[None, :, :]
        d2 = np.sum(D * D, axis=-1)
        np.fill_diagonal(d2, 1e9)
        v = np.maximum(0.0, tgt * tgt - d2)
        e += kappa * 0.5 * float(np.sum(v * v))
        gX += kappa * (-4.0) * np.sum(v[:, :, None] * D, axis=1)
        for c in (x1, x2):
            Y = X - c
            y2 = np.sum(Y * Y, axis=1)
            w = np.maximum(0.0, tgt * tgt - y2)
            e += kappa * float(np.sum(w * w))
            gX += kappa * (-4.0) * w[:, None] * Y
        return e, gX.ravel()

    z = X0.ravel()
    for kappa, beta in [(1e1, 2.0), (1e2, 4.0), (1e3, 8.0), (1e4, 16.0), (1e5, 32.0), (1e6, 64.0), (1e7, 64.0)]:
        res = minimize(
            obj_and_grad,
            z,
            args=(kappa, a * (1.0 + 3e-6), beta),
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": maxiter, "maxcor": 25},
        )
        z = res.x
    X = z.reshape(m, 3)
    va = a**-12 - 2.0 * a**-6
    r1 = np.linalg.norm(X - x1, axis=1)
    r2 = np.linalg.norm(X - x2, axis=1)
    e1 = float(np.sum(r1**-12 - 2.0 * r1**-6)) + va
    e2 = float(np.sum(r2**-12 - 2.0 * r2**-6)) + va
    D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=-1)
    np.fill_diagonal(D, 9.0)
    min_ratio = min(float(D.min()), float(r1.min()), float(r2.min())) / a
    return {
        "mode": "asymmetric",
        "a": a,
        "d0": d0,
        "Rfree": Rfree,
        "seed": seed,
        "n_total": 2 + len(X),
        "e1": e1,
        "e2": e2,
        "max_e": max(e1, e2),
        "min_free_ratio": min_ratio,
        "X": X,
    }


def save_symmetric_witness(res, out_path):
    q = 2**30
    a_frac = Fraction(res["a"]).limit_denominator(10**6)
    pos_int = [[int(round(c * q)) for c in p] for p in res["pos"]]
    # Ensure pos_int has x > 0 strictly so mirror is clean
    mid_int = [[0, int(round(p[1] * q)), int(round(p[2] * q))] for p in res["mid"]]
    data = {
        "mode": "symmetric",
        "a": str(a_frac),
        "scale": q,
        "pos_points": pos_int,
        "mid_points": mid_int,
        "metadata": {
            "d0": res["d0"],
            "Rfree": res["Rfree"],
            "seed": res["seed"],
            "e1_float": res["e1"],
            "e2_float": res["e2"],
        },
    }
    Path(out_path).write_text(json.dumps(data), encoding="utf-8")


def verify_witness_exact(path, perturb=False):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    a = Fraction(data["a"])
    scale = int(data["scale"])
    # Common integer denominator L = 2 * scale * a.denominator so x1 = (-a/2, 0, 0), x2 = (+a/2, 0, 0) are exact integers!
    a_num = a.numerator
    a_den = a.denominator
    L = 2 * scale * a_den
    half_a_scaled = a_num * scale
    pts = [[-half_a_scaled, 0, 0], [half_a_scaled, 0, 0]]
    if data.get("mode") == "symmetric":
        for p in data["pos_points"]:
            px, py, pz = int(p[0]) * 2 * a_den, int(p[1]) * 2 * a_den, int(p[2]) * 2 * a_den
            pts.append([px, py, pz])
            pts.append([-px, py, pz])
        for p in data["mid_points"]:
            pts.append([0, int(p[1]) * 2 * a_den, int(p[2]) * 2 * a_den])
    else:
        for p in data["points"]:
            pts.append([int(c) * 2 * a_den for c in p])
    if perturb:
        pts[1][0] -= 1
    n = len(pts)
    thresh = (2 * a_num * scale) ** 2  # (a * L)^2
    min_d2 = None
    min_pair = None
    violations = 0
    for i in range(n):
        xi, yi, zi = pts[i]
        for j in range(i + 1, n):
            dx = xi - pts[j][0]
            dy = yi - pts[j][1]
            dz = zi - pts[j][2]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < thresh:
                violations += 1
            if min_d2 is None or d2 < min_d2:
                min_d2 = d2
                min_pair = (i, j)

    L2 = L * L
    def atom_e(idx):
        xi, yi, zi = pts[idx]
        s6 = Fraction(0)
        s12 = Fraction(0)
        for j in range(n):
            if j == idx:
                continue
            dx = xi - pts[j][0]
            dy = yi - pts[j][1]
            dz = zi - pts[j][2]
            d2 = dx * dx + dy * dy + dz * dz
            u2 = Fraction(L2, d2)
            u6 = u2 * u2 * u2
            s6 += u6
            s12 += u6 * u6
        return s12 - 2 * s6

    e1 = atom_e(0)
    e2 = atom_e(1)
    # Float diagnostics: force magnitudes at x1, x2 and max atomic energy across free atoms
    arr = np.array(pts, dtype=np.float64) / float(L)
    diff = arr[:, None, :] - arr[None, :, :]
    d2f = np.sum(diff * diff, axis=-1)
    np.fill_diagonal(d2f, 1e9)
    inv_r2 = 1.0 / d2f
    inv_r6 = inv_r2**3
    inv_r12 = inv_r6**2
    e_all = np.sum(inv_r12 - 2.0 * inv_r6, axis=1)
    # Force on atom i: -grad_{x_i} E = -sum_{j!=i} (-12 r^-14 + 12 r^-8)(x_i - x_j)
    fcoef = 12.0 * (inv_r12 - inv_r6) * inv_r2
    np.fill_diagonal(fcoef, 0.0)
    forces = np.sum(fcoef[:, :, None] * diff, axis=1)
    f_norms = np.linalg.norm(forces, axis=1)

    return {
        "n": n,
        "a": str(a),
        "a_float": float(a),
        "pairs": n * (n - 1) // 2,
        "violations": violations,
        "min_pair": min_pair,
        "min_dist2_over_a2": str(Fraction(min_d2, thresh)),
        "min_dist2_over_a2_float": float(Fraction(min_d2, thresh)),
        "E1_exact_float": float(e1),
        "E2_exact_float": float(e2),
        "E1_eq_E2": e1 == e2,
        "both_le_neg1": (e1 <= -1 and e2 <= -1),
        "force_x1_norm": float(f_norms[0]),
        "force_x2_norm": float(f_norms[1]),
        "force_x1_x": float(forces[0, 0]),
        "force_x2_x": float(forces[1, 0]),
        "max_atom_E": float(np.max(e_all)),
        "max_atom_E_idx": int(np.argmax(e_all)),
        "n_atoms_E_gt_neg1": int(np.sum(e_all > -1.0)),
    }


def main():
    t0 = time.time()
    mode = sys.argv[1] if len(sys.argv) > 1 else "scan"
    if mode == "check":
        res = verify_witness_exact(sys.argv[2], perturb=False)
        print(json.dumps(res, indent=2))
        bad = verify_witness_exact(sys.argv[2], perturb=True)
        print("NEGATIVE CONTROL (perturb x2 by -1/L):", bad["violations"], bad["min_dist2_over_a2_float"])
        return

    out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(".")
    out_dir.mkdir(parents=True, exist_ok=True)
    print("=== TWO-ENDPOINT LJ MINIMAL-DISTANCE SCAN (symmetric E1 == E2) ===", flush=True)
    best_by_a = {}
    for a in [0.78, 0.77, 0.76, 0.755, 0.75, 0.745, 0.74, 0.735, 0.73]:
        best = None
        for d0, seed in [(a * 1.03, 0), (0.80, 1), (0.90, 2), (0.97, 3)]:
            res = optimize_symmetric(a, d0, 3.5, seed, maxiter=800)
            print(
                f"  sym a={a:.3f} d0={d0:.3f} s={seed}: N={res['n_total']:3d} "
                f"E1=E2={res['e1']:+.6f} min_free/a={res['min_free_ratio']:.7f}",
                flush=True,
            )
            if best is None or res["e1"] < best["e1"]:
                best = res
        best_by_a[a] = best

    # Refine near the zero-crossing of E1 + 1 = 0
    feasible = sorted([a for a, r in best_by_a.items() if r["e1"] <= -1.0])
    infeasible = sorted([a for a, r in best_by_a.items() if r["e1"] > -1.0])
    if feasible:
        a_hi = feasible[0]
        a_lo = max(infeasible) if infeasible else a_hi - 0.01
        print(f"\n=== FINE SYMMETRIC SCAN IN [{a_lo:.3f}, {a_hi:.3f}] (Rfree=3.7, more seeds) ===", flush=True)
        for a in np.arange(a_hi - 0.001, max(a_lo - 0.001, 0.720), -0.001):
            a = round(float(a), 3)
            if a in best_by_a and best_by_a[a]["e1"] <= -1.0:
                continue
            best = None
            for d0, seed in [(a * 1.02, 10), (0.80, 11), (0.85, 12), (0.92, 13)]:
                res = optimize_symmetric(a, d0, 3.7, seed, maxiter=1000)
                print(
                    f"  fine a={a:.3f} d0={d0:.3f} s={seed}: N={res['n_total']:3d} "
                    f"E1=E2={res['e1']:+.6f} min_free/a={res['min_free_ratio']:.7f}",
                    flush=True,
                )
                if best is None or res["e1"] < best["e1"]:
                    best = res
            best_by_a[a] = best
            if best["e1"] > -1.0:
                # Try one asymmetric check at this a!
                print(f"  -> checking asymmetric at a={a:.3f}...", flush=True)
                for d0, seed in [(a * 1.02, 20), (0.82, 21)]:
                    ra = optimize_asymmetric(a, d0, 3.6, seed, maxiter=1000)
                    print(
                        f"    asym a={a:.3f} d0={d0:.3f} s={seed}: N={ra['n_total']:3d} "
                        f"E1={ra['e1']:+.6f} E2={ra['e2']:+.6f} max={ra['max_e']:+.6f} min_free/a={ra['min_free_ratio']:.7f}",
                        flush=True,
                    )
                if best["e1"] > -0.2:
                    break

    # Save and exact-verify the tightest feasible symmetric witness!
    feas_all = sorted([a for a, r in best_by_a.items() if r["e1"] <= -1.0])
    print(f"\nFeasible symmetric a values: {feas_all}", flush=True)
    if feas_all:
        a_best = feas_all[0]
        wpath = out_dir / f"witness_two_end_{a_best:.3f}.json"
        save_symmetric_witness(best_by_a[a_best], wpath)
        print(f"Saved {wpath}; running exact integer/Fraction verification...", flush=True)
        vres = verify_witness_exact(wpath, perturb=False)
        print("EXACT CHECK:", json.dumps(vres, indent=2), flush=True)
        vbad = verify_witness_exact(wpath, perturb=True)
        print(f"NEGATIVE CONTROL: violations={vbad['violations']}, min_dist2/a2={vbad['min_dist2_over_a2_float']:.12f}", flush=True)
        # Also save a slightly tighter control (one step above if different)
        if len(feas_all) >= 2 and feas_all[1] - feas_all[0] <= 0.006:
            pass
    print(f"\nALL DONE in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
