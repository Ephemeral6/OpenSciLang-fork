"""Scan the low spectrum of every (momentum, spin-flip) block of the Lx x Ly torus over u in [0,1].

usage: python scan.py Lx Ly npts nproc out.json
K(u) = (1-u) H1 + u H2; per block keep the lowest NEV levels with <S^2> and reflection parities.
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
from ed46 import *

Lx, Ly, npts, nproc, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
NEV = 3
N = Lx * Ly
nn, nnn = bond_lists(Lx, Ly)
d1, d2 = bonds_by_distance(Lx, Ly)
assert check_bonds(nn) == set(map(frozenset, d1)) and check_bonds(nnn) == set(map(frozenset, d2))
t0 = time.time()
SEC = Sector(Lx, Ly, N // 2)
SEC.exchange_terms(nn)
SEC.exchange_terms(nnn)
PAIRS = [(i, j) for i in range(N) for j in range(i + 1, N)]
SEC.exchange_terms(PAIRS)
REFL = reflections(Lx, Ly)
print("bonds %d %d  states %d reps %d  setup %.1fs" % (len(nn), len(nnn), len(SEC.states), len(SEC.reps), time.time() - t0), flush=True)
US = np.linspace(0.0, 1.0, npts)


def keeps(mx, my, name):
    if name == "sx":
        return (2 * mx) % Lx == 0
    if name == "sy":
        return (2 * my) % Ly == 0
    if name == "sd":
        return mx == my
    return False


def work(args):
    mx, my, p = args
    ck = "%s.blk_%d_%d_%+d" % (out, mx, my, p)
    if os.path.exists(ck):
        return json.load(open(ck))
    t = time.time()
    b = Block(SEC, mx, my, p)
    H1, H2, S2 = b.heis(nn), b.heis(nnn), b.s2()
    R = {nm: b.perm_op(pm) for nm, pm in REFL.items() if keeps(mx, my, nm)}
    rows = []
    # generic start vector (all S and reflection parities present); a warm start from the previous
    # eigenvector would stay inside its S / parity subsector and can skip levels of the block
    v0 = np.random.default_rng(1000 * mx + 10 * my + (p > 0)).standard_normal(b.dim)
    if not b.real:
        v0 = v0 + 1j * np.random.default_rng(1000 * mx + 10 * my + (p > 0) + 7).standard_normal(b.dim)
    for u in US:
        K = (1 - u) * H1 + u * H2
        if b.dim <= 2000:  # small (4x4) blocks: dense, so exact doublets (C4v irrep E) are not missed
            w, v = np.linalg.eigh(K.toarray())
            w, v = w[:NEV], v[:, :NEV]
        else:
            w, v = lowest(K, min(NEV, b.dim), v0=v0)
        lv = []
        for e, vec in zip(w, v.T):
            res = np.linalg.norm(K @ vec - e * vec)
            s2 = np.vdot(vec, S2 @ vec).real
            par = {nm: round(float(np.vdot(vec, Rm @ vec).real), 6) for nm, Rm in R.items()}
            lv.append({"E": float(e), "S2": round(float(s2), 8), "res": float(res), "par": par})
        rows.append({"u": float(u), "lev": lv})
    res = {"mx": mx, "my": my, "p": p, "dim": b.dim, "rows": rows, "sec": time.time() - t}
    json.dump(res, open(ck, "w"))
    return res


if __name__ == "__main__":
    jobs = [(mx, my, p) for mx in range(Lx // 2 + 1) for my in range(Ly // 2 + 1) for p in (1, -1)]
    jobs.sort(key=lambda j: -(j[0] == 0 and j[1] == 0))
    with Pool(nproc) as pool:
        res = pool.map(work, jobs, chunksize=1)
    for r in res:
        print("block k=(%d,%d) p=%+d dim %d  %.1fs" % (r["mx"], r["my"], r["p"], r["dim"], r["sec"]), flush=True)
    json.dump({"Lx": Lx, "Ly": Ly, "us": list(map(float, US)), "blocks": res}, open(out, "w"))
    print("total %.1fs" % (time.time() - t0))
