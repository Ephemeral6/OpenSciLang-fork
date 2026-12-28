#!/usr/bin/env python3
"""Fast parallel search + exact integer/Fraction verification for the two-endpoint
Lennard-Jones minimal-distance limit: E1 <= -1 AND E2 <= -1 with all pair dists >= a.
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

# Reuse exact verifier & builder from sibling script
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lj_two_endpoint_search import (
    build_symmetric_init,
    optimize_symmetric,
    optimize_asymmetric,
    save_symmetric_witness,
    verify_witness_exact,
)


def _worker_sym(args):
    a, d0, Rfree, seed, maxiter = args
    res = optimize_symmetric(a, d0, Rfree, seed, maxiter=maxiter)
    # Strip huge arrays for compact return unless needed? Keep them!
    return res


def _worker_asym(args):
    a, d0, Rfree, seed, maxiter = args
    return optimize_asymmetric(a, d0, Rfree, seed, maxiter=maxiter)


def main():
    t0 = time.time()
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("lj_two_end")
    out_dir.mkdir(parents=True, exist_ok=True)
    print("=== FAST PARALLEL TWO-ENDPOINT LJ SCAN (Rfree=3.0, maxiter=400) ===", flush=True)

    # First coarse scan across a = 0.76, 0.75, 0.745, 0.74, 0.735, 0.73, 0.725
    tasks = []
    for a in [0.755, 0.75, 0.745, 0.74, 0.735, 0.73, 0.725]:
        for d0, seed in [(a * 1.03, 0), (0.82, 1), (0.90, 2)]:
            tasks.append((a, d0, 3.0, seed, 350))

    best_by_a = {}
    with ProcessPoolExecutor(max_workers=4) as ex:
        for res in ex.map(_worker_sym, tasks):
            a = res["a"]
            print(
                f"  sym a={a:.3f} d0={res['d0']:.3f} s={res['seed']}: N={res['n_total']:3d} "
                f"E1=E2={res['e1']:+.6f} min_free/a={res['min_free_ratio']:.7f}",
                flush=True,
            )
            if a not in best_by_a or res["e1"] < best_by_a[a]["e1"]:
                best_by_a[a] = res

    feas = sorted([a for a, r in best_by_a.items() if r["e1"] <= -1.0])
    infeas = sorted([a for a, r in best_by_a.items() if r["e1"] > -1.0])
    print(f"\nCoarse feasible: {feas}; infeasible: {infeas}", flush=True)

    if feas:
        a_hi = feas[0]
        a_lo = max(infeas) if infeas else a_hi - 0.005
        print(f"=== FINE SYMMETRIC SCAN IN [{a_lo:.3f}, {a_hi:.3f}] (Rfree=3.5, maxiter=700) ===", flush=True)
        ftasks = []
        for k in range(1, int(round((a_hi - a_lo) / 0.001)) + 1):
            a = round(a_hi - 0.001 * k, 3)
            if a < 0.720:
                continue
            for d0, seed in [(a * 1.02, 10), (0.80, 11), (0.86, 12), (0.92, 13)]:
                ftasks.append((a, d0, 3.5, seed, 700))
        if ftasks:
            with ProcessPoolExecutor(max_workers=4) as ex:
                for res in ex.map(_worker_sym, ftasks):
                    a = res["a"]
                    print(
                        f"  fine a={a:.3f} d0={res['d0']:.3f} s={res['seed']}: N={res['n_total']:3d} "
                        f"E1=E2={res['e1']:+.6f} min_free/a={res['min_free_ratio']:.7f}",
                        flush=True,
                    )
                    if a not in best_by_a or res["e1"] < best_by_a[a]["e1"]:
                        best_by_a[a] = res

    # Also test asymmetric optimization at tightest infeasible (if any) and tightest feasible!
    feas_all = sorted([a for a, r in best_by_a.items() if r["e1"] <= -1.0])
    infeas_all = sorted([a for a, r in best_by_a.items() if r["e1"] > -1.0])
    a_test = []
    if infeas_all:
        a_test.append(max(infeas_all))
    if feas_all:
        a_test.append(feas_all[0])
    if a_test:
        print(f"\n=== ASYMMETRIC CONTROLS AT {a_test} (Rfree=3.3, maxiter=600) ===", flush=True)
        atasks = [(a, d0, 3.3, sd, 600) for a in a_test for d0, sd in [(a * 1.02, 20), (0.82, 21)]]
        with ProcessPoolExecutor(max_workers=4) as ex:
            for ra in ex.map(_worker_asym, atasks):
                print(
                    f"  asym a={ra['a']:.3f} d0={ra['d0']:.3f} s={ra['seed']}: N={ra['n_total']:3d} "
                    f"E1={ra['e1']:+.6f} E2={ra['e2']:+.6f} max={ra['max_e']:+.6f} min_free/a={ra['min_free_ratio']:.7f}",
                    flush=True,
                )

    # Polish & exact-verify the tightest feasible symmetric witness!
    if feas_all:
        a_best = feas_all[0]
        print(f"\n=== POLISHING & EXACT VERIFICATION AT a={a_best:.3f} (Rfree=3.6, maxiter=1000) ===", flush=True)
        best = best_by_a[a_best]
        # Polish with larger Rfree too
        pol_tasks = [(a_best, best["d0"], 3.6, sd, 900) for sd in (best["seed"], 30, 31, 32)]
        with ProcessPoolExecutor(max_workers=4) as ex:
            for rp in ex.map(_worker_sym, pol_tasks):
                print(f"  polish a={a_best:.3f} s={rp['seed']}: N={rp['n_total']} E1=E2={rp['e1']:+.6f} min_free/a={rp['min_free_ratio']:.7f}", flush=True)
                if rp["e1"] < best["e1"]:
                    best = rp
        wpath = out_dir / f"witness_two_end_{a_best:.3f}.json"
        save_symmetric_witness(best, wpath)
        vres = verify_witness_exact(wpath, perturb=False)
        print("EXACT CHECK:", json.dumps(vres, indent=2), flush=True)
        vbad = verify_witness_exact(wpath, perturb=True)
        print(f"NEGATIVE CONTROL (perturb x2 by -1/L): violations={vbad['violations']}, min_dist2/a2={vbad['min_dist2_over_a2_float']:.12f}", flush=True)

    print(f"\nALL DONE in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
