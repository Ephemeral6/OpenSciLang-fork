#!/usr/bin/env python3
"""Random hydrogen arrangements on a fixed O frame: K random directed-loop reversals (no relaxation in between,
so donor/acceptor counts and dangling H are kept), then one rigid relaxation. Prints E(sample) - E(start).
usage: randloops.py START.xyz K NSAMPLES SEED"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hreorient as h

start, K, ns, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
O0, R0 = h.to_rigid(h.read_xyz(start))
O0, R0, E0, _ = h.relax(O0, R0, gtol=1e-4)
d = np.linalg.norm(O0[:, None] - O0[None], axis=-1)
nbrs = [list(np.where((d[i] < 3.3) & (np.arange(len(O0)) != i))[0]) for i in range(len(O0))]
for s in range(ns):
    R, done = R0.copy(), 0
    while done < K:
        mv = h.move(O0, R, rng, nbrs, only_loop=True)
        if mv is not None:
            R, done = mv[0], done + 1
    O, R, E, f = h.relax(O0.copy(), R, gtol=1e-4)
    print(f"K={K} sample={s} dE={E - E0:+.3f} fmax={f:.1e}", flush=True)
