"""Refine level crossings / gap minimum and tabulate low levels at fixed g.

usage: python refine.py Lx Ly tasks.json nproc out.json
tasks.json: {"levels": [g, ...],
             "cross": [[[mx,my,p,S,skipgs],[mx,my,p,S,skipgs], u_lo, u_hi], ...],
             "gapmin": [u_lo, u_hi, [[mx,my,p,S,skipgs], ...]]}
A level spec picks the lowest level of total spin S in block (mx,my,p) (skipgs: skip the block's
lowest level, used for the excited singlet in the ground-state block).
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from multiprocessing import Pool
from scipy.optimize import brentq, minimize_scalar
from ed46 import *

Lx, Ly, tf, nproc, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), sys.argv[5]
TASKS = json.load(open(tf))
N = Lx * Ly
nn, nnn = bond_lists(Lx, Ly)
check_bonds(nn); check_bonds(nnn)
SEC = Sector(Lx, Ly, N // 2)
SEC.exchange_terms(nn); SEC.exchange_terms(nnn)
SEC.exchange_terms([(i, j) for i in range(N) for j in range(i + 1, N)])
REFL = reflections(Lx, Ly)
NEV = 4
_cache = {}


def block(mx, my, p):
    key = (mx, my, p)
    if key not in _cache:
        b = Block(SEC, mx, my, p)
        R = {}
        for nm, pm in REFL.items():
            if (nm == "sx" and (2 * mx) % Lx == 0) or (nm == "sy" and (2 * my) % Ly == 0) or (nm == "sd" and mx == my):
                R[nm] = b.perm_op(pm)
        _cache[key] = (b, b.heis(nn), b.heis(nnn), b.s2(), R)
    return _cache[key]


def levels(mx, my, p, u, nev=NEV, with_par=False):
    b, H1, H2, S2, R = block(mx, my, p)
    K = (1 - u) * H1 + u * H2
    w, v = lowest(K, min(nev, b.dim), tol=1e-15)
    out = []
    for e, vec in zip(w, v.T):
        s2 = np.vdot(vec, S2 @ vec).real
        par = {nm: round(float(np.vdot(vec, Rm @ vec).real), 6) for nm, Rm in R.items()} if with_par else None
        out.append((float(e), float(s2), float(np.linalg.norm(K @ vec - e * vec))) + ((par,) if with_par else ()))
    return out


def spec_level(spec, u):
    mx, my, p, S, skip = spec
    lv = levels(mx, my, p, u)
    if skip:
        lv = lv[1:]
    for e, s2, res in lv:
        if abs(s2 - S * (S + 1)) < 1e-6:
            return e
    raise RuntimeError("spin %d not found in %s at u=%r" % (S, spec, u))


def do_cross(t):
    a, b, lo, hi = t
    f = lambda u: spec_level(a, u) - spec_level(b, u)
    flo, fhi = f(lo), f(hi)
    assert flo * fhi < 0, (t, flo, fhi)
    u = brentq(f, lo, hi, xtol=1e-15, rtol=1e-15, maxiter=200)
    # bracket by sign at u -/+ 1e-12
    d = 1e-11
    sl, sh = np.sign(f(u - d)), np.sign(f(u + d))
    return {"a": a, "b": b, "u": u, "g": u / (1 - u), "sign_below": float(sl), "sign_above": float(sh),
            "E_at": spec_level(a, u)}


def do_levels(g):
    u = g / (1 + g)
    res = []
    for mx in range(Lx // 2 + 1):
        for my in range(Ly // 2 + 1):
            for p in (1, -1):
                for e, s2, r, par in levels(mx, my, p, u, nev=6, with_par=True):
                    res.append({"mx": mx, "my": my, "p": p, "E": e * (1 + g), "S2": round(s2, 8), "res": r * (1 + g), "par": par})
    res.sort(key=lambda x: x["E"])
    return {"g": g, "levels": res}


def do_gapmin(t):
    lo, hi, specs = t
    gs = [0, 0, 1, 0, False]
    f = lambda u: min(spec_level(s, u) for s in specs) - spec_level(gs, u)
    r = minimize_scalar(f, bounds=(lo, hi), method="bounded", options={"xatol": 1e-10})
    return {"u": r.x, "g": r.x / (1 - r.x), "delta": r.fun, "delta_lo": f(lo), "delta_hi": f(hi)}


def run(item):
    kind, t = item
    t0 = time.time()
    if kind == "cross":
        r = do_cross(t)
    elif kind == "levels":
        r = do_levels(t)
    else:
        r = do_gapmin(t)
    r["kind"] = kind
    r["sec"] = time.time() - t0
    print(kind, json.dumps(r)[:300], flush=True)
    return r


if __name__ == "__main__":
    items = [("levels", g) for g in TASKS.get("levels", [])]
    items += [("cross", t) for t in TASKS.get("cross", [])]
    if "gapmin" in TASKS:
        items.append(("gapmin", TASKS["gapmin"]))
    with Pool(nproc) as pool:
        res = pool.map(run, items, chunksize=1)
    json.dump(res, open(out, "w"), indent=1)
