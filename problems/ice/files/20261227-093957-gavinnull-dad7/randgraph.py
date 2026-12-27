#!/usr/bin/env python3
"""Random hydrogen arrangements on a fixed O frame, done on the hydrogen-bond digraph of the start structure:
K random directed-loop reversals on the graph (donor/acceptor counts and dangling H kept), then each changed
molecule is rebuilt once with its H pointing at the O of its acceptors (dangling H keep their start direction),
unchanged molecules keep their start orientation, and the cluster is relaxed once. Prints E - E(start).
usage: randgraph.py START.xyz K NSAMPLES SEED"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hreorient as h

start, K, ns, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
rng = np.random.default_rng(seed)
O0, R0 = h.to_rigid(h.read_xyz(start))
O0, R0, E0, _ = h.relax(O0, R0, gtol=1e-4)
N = len(O0)
H0 = h.atoms(O0, R0)[:, :2]
tgt0 = [[None, None] for _ in range(N)]          # acceptor index per H, or None = dangling
for i, k, j in h.hbonds(O0, R0):
    tgt0[i][k] = j
pairs0 = {(i, j) for i in range(N) for j in tgt0[i] if j is not None}
print(f"start E={E0:.4f} bonds {len(pairs0)}", flush=True)
for s in range(ns):
    tgt = [list(t) for t in tgt0]
    done = tries = 0
    while done < K and tries < 100 * K:
        tries += 1
        v = int(rng.integers(N)); path, seen = [], {}
        while v not in seen:
            outs = [k for k in (0, 1) if tgt[v][k] is not None]
            if not outs:
                break
            seen[v] = len(path); path.append(v)
            v = tgt[v][outs[int(rng.integers(len(outs)))]]
        else:
            cyc = path[seen[v]:]
            if len(cyc) < 3:
                continue
            L = len(cyc)
            new = {}
            for idx, a in enumerate(cyc):
                nxt, prv = cyc[(idx + 1) % L], cyc[idx - 1]
                k = tgt[a].index(nxt)
                new[a] = (k, prv)
            for a, (k, prv) in new.items():
                tgt[a][k] = prv
            done += 1
    R = R0.copy()
    changed = 0
    for i in range(N):
        if tgt[i] != tgt0[i]:
            changed += 1
            dirs = [h.unit(O0[j] - O0[i]) if j is not None else h.unit(H0[i, k] - O0[i]) for k, j in enumerate(tgt[i])]
            R[i] = h.frame_from_h(np.zeros(3), dirs[0], dirs[1])
    pre = {(i, j) for i, k, j in h.hbonds(O0, R)}
    O, R2, E, f = h.relax(O0.copy(), R, gtol=1e-4)
    post = {(i, j) for i, k, j in h.hbonds(O, R2)}
    want = {(i, j) for i in range(N) for j in tgt[i] if j is not None}
    print(f"K={K} s={s} flips={done} changed={changed} dE={E - E0:+.3f} fmax={f:.1e} intended-bonds recognised pre {len(pre & want)}/{len(want)} "
          f"post {len(post & want)} Omax {np.linalg.norm(O - O0, axis=1).max():.2f}", flush=True)
