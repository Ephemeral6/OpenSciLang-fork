#!/usr/bin/env python3
"""Pair-distance shells of the triangular lattice, FCC and HCP (c/a = 1.632763305) at the
energy-optimal scale, their energies (direct sum to radius RMAX + continuum tail), cumulative
neighbour counts and energy per distance window.  Floating point (numerical only).
usage: python lattices.py OUT.json
"""
import json, sys
import numpy as np

RMAX = 30.0


def V(r):
    return r ** -12.0 - 2.0 * r ** -6.0


def points(basisvecs, motif, rmax):
    B = np.array(basisvecs, float)
    dim = B.shape[0]
    m = int(np.ceil(rmax / min(np.linalg.svd(B, compute_uv=False)))) + 2
    rng = np.arange(-m, m + 1)
    grids = np.meshgrid(*([rng] * dim), indexing='ij')
    idx = np.stack([g.ravel() for g in grids], 1)
    P = idx @ B
    out = []
    for t in motif:
        Q = P + np.array(t)
        d = np.linalg.norm(Q, axis=1)
        out.append(d[(d > 1e-9) & (d <= rmax)])
    return np.concatenate(out), len(motif)


def lattice(name):
    if name == 'tri':
        B = [[1, 0], [0.5, np.sqrt(3) / 2]]
        d, nm = points(B, [[0, 0]], RMAX)
        dens = 2 / np.sqrt(3)
        return d, 1, dens, 2
    if name == 'fcc':
        B = [[0, .5, .5], [.5, 0, .5], [.5, .5, 0]]
        B = np.array(B) * np.sqrt(2)
        d, nm = points(B, [[0, 0, 0]], RMAX)
        return d, 1, np.sqrt(2), 3
    if name == 'hcp':
        q = 1.632763305
        B = [[1, 0, 0], [0.5, np.sqrt(3) / 2, 0], [0, 0, q]]
        mot = [[0, 0, 0], [0.5, 0.5 / np.sqrt(3), q / 2]]
        # distances from atom 0 (both atoms are equivalent by symmetry)
        Bm = np.array(B)
        m = int(RMAX / 0.8) + 2
        rng = np.arange(-m, m + 1)
        g = np.stack([x.ravel() for x in np.meshgrid(rng, rng, np.arange(-m // 1, m + 1), indexing='ij')], 1)
        P = g @ Bm
        ds = []
        for t in mot:
            dd = np.linalg.norm(P + np.array(t), axis=1)
            ds.append(dd[(dd > 1e-9) & (dd <= RMAX)])
        d = np.concatenate(ds)
        vol = np.sqrt(3) / 2 * q / 2  # volume per atom
        return d, 1, 1 / vol, 3


def analyse(name):
    d, _, dens, dim = lattice(name)
    # energy with scale t: sum_j V(t d_j)/2 + tail
    def sums(p):
        s = np.sum(d ** -p)
        if dim == 3:
            s += dens * 4 * np.pi * RMAX ** (3 - p) / (p - 3)
        else:
            s += dens * 2 * np.pi * RMAX ** (2 - p) / (p - 2)
        return s
    A6, A12 = sums(6) / 2, sums(12) / 2
    t = (A12 / A6) ** (1 / 6)
    E = -A6 ** 2 / A12
    ds = np.sort(d) * t
    # shells
    shells = []
    i = 0
    while i < len(ds) and ds[i] < 4.0:
        j = i
        while j < len(ds) and ds[j] - ds[i] < 1e-6:
            j += 1
        shells.append([float(ds[i]), j - i])
        i = j
    return {'name': name, 'scale_nn': float(ds[0]), 'E': float(E), 'density': float(dens / t ** dim),
            'shells_lt4': shells}


if __name__ == '__main__':
    out = {n: analyse(n) for n in ['tri', 'fcc', 'hcp']}
    for n, v in out.items():
        print(n, 'E =', v['E'], 'nn =', v['scale_nn'], 'density =', v['density'])
        print('  shells:', [(round(r, 5), c) for r, c in v['shells_lt4'][:10]])
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
