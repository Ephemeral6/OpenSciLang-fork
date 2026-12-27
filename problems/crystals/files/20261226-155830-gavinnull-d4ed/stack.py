"""Relax every close-packed stacking whose primitive cell has n <= NMAX atoms, starting from ideal positions.

A stacking is a cyclic word over {h, c} of length n with an even number of h (otherwise the
+/- (Hagg) sequence, and hence the structure, has period 2n).  Words are taken up to rotation
and reversal, and only primitive ones are kept.  Each is relaxed with the same Ewald energy
and optimiser as search.py (all 3n+3 cell and position variables free).

usage: python stack.py NMAX OUT.json
"""
import itertools
import json
import math
import sys

import numpy as np

import search as S


def canonical(w):
    n = len(w)
    variants = [w[i:] + w[:i] for i in range(n)]
    r = w[::-1]
    variants += [r[i:] + r[:i] for i in range(n)]
    return min(variants)


def primitive(w):
    """The +/- sequence has a shorter period d iff w has period d and w[:d] has an even number of h."""
    n = len(w)
    return all(w != w[d:] + w[:d] or w[:d].count("h") % 2 for d in range(1, n) if n % d == 0)


def build(word):
    """Ideal stacking: layer k sits at lateral class sigma_k, sigma_{k+1} = sigma_k + s_k.
    Letter k describes layer k: h if s_{k-1} != s_k (neighbours above and below coincide), c otherwise."""
    n = len(word)
    s = [1]
    for k in range(1, n):
        s.append(-s[-1] if word[k] == "h" else s[-1])
    # closure: letter 0 compares s_{n-1} and s_0
    assert (word[0] == "h") == (s[-1] != s[0])
    sigma = [0]
    for k in range(n - 1):
        sigma.append(sigma[-1] + s[k])
    shift = (sigma[-1] + s[-1]) % 3
    h = math.sqrt(2 / 3)
    a1, a2 = np.array([1.0, 0, 0]), np.array([0.5, math.sqrt(3) / 2, 0])
    c = shift / 3 * (a1 + a2) + np.array([0, 0, n * h])
    cell = np.array([a1, a2, c])
    X = np.array([(sig % 3) / 3 * (a1 + a2) + np.array([0, 0, k * h]) for k, sig in enumerate(sigma)])
    frac = np.linalg.solve(cell.T, X.T).T
    return cell, frac


def main():
    nmax, out = int(sys.argv[1]), sys.argv[2]
    res = []
    for n in range(1, nmax + 1):
        words = sorted({canonical("".join(w)) for w in itertools.product("hc", repeat=n)
                        if "".join(w).count("h") % 2 == 0 and primitive("".join(w))})
        for w in words:
            cell, frac = build(w)
            cell = cell * (n / abs(np.linalg.det(cell))) ** (1 / 3)
            kind0 = S.classify(cell, frac)[0]
            cs, fs = S.standardise(cell, frac)
            f0, _ = S.objective(S.pack(cs, fs), n, S.build_lists(cs, fs))
            cell, frac, f, gn, nit, nseg = S.relax(cell, frac, n)
            kind = S.classify(cell, frac)[0]
            res.append(dict(n=n, word=w, ideal_energy=f0, energy=f, grad=gn, shells_ideal=kind0, shells=kind,
                            hex_fraction=w.count("h") / n, cell=cell.tolist(), frac=frac.tolist()))
            print("n=%d %-8s h=%.3f ideal %.12f relaxed %.12f grad %.1e shells %s" % (n, w, w.count("h") / n, f0, f, gn, kind), flush=True)
    json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
