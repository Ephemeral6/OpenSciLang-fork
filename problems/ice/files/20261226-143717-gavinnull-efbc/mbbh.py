#!/usr/bin/env python3
"""Short basin hopping directly in MB-pol (MBX through the topic's mbpol.py), with hydrogen-bond loop reversals.

  mbbh.py START.xyz OUTPREFIX SECONDS SEED KT CORE      CORE = free (reject ice core >= 10) or ice (require it)

Moves: reverse a directed hydrogen-bond ring (70 %), turn one or two molecules by 60-180 degrees about O (30 %).
The loop move follows the idea of rivals.cpp (record 20261226-124301-gavinnull-c2b0), rewritten here for flexible
molecules: each molecule of the ring points one H at the O of its predecessor and keeps its bond lengths and angle.
Every trial is relaxed with L-BFGS-B until the largest gradient component is below 0.05 kJ/mol/A (the tolerance of
mbpol.py relax) and accepted by the Metropolis rule at kT. Trials with two O closer than 2.3 A, a cluster that is not
connected (O-O 4 A), or the wrong ice class are rejected. Writes OUTPREFIX.xyz (best) and OUTPREFIX.log.
"""
import math, random, sys, time
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, str(Path(__file__).resolve().parent / "tools"))
import water, mbpol

start, prefix, seconds, seed, kT, mode = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), sys.argv[6]
rng = random.Random(seed)
_, mols = next(water.read(start))
n = len(mols)
system = mbpol.System(mols)
calls = [0]


def eg(x):
    calls[0] += 1
    e, g = system.gradient(list(x))
    return e, np.array(g)


def relax(x):
    r = minimize(eg, np.array(x), jac=True, method="L-BFGS-B", options={"gtol": 0.05, "maxiter": 4000, "maxcor": 20, "ftol": 1e-13})
    return r.x, r.fun, float(np.abs(r.jac).max())


def as_mols(x):
    x = np.asarray(x).reshape(n, 3, 3)
    return [[list(a) for a in m] for m in x]


def valid(x):
    m = np.asarray(x).reshape(n, 3, 3)
    o = m[:, 0]
    d = np.linalg.norm(o[:, None] - o[None], axis=2)
    np.fill_diagonal(d, 9.0)
    if d.min() < 2.3:
        return False, -1
    seen, todo = {0}, [0]
    while todo:
        a = todo.pop()
        for b in np.nonzero(d[a] < 4.0)[0]:
            if b not in seen:
                seen.add(int(b)); todo.append(int(b))
    if len(seen) < n:
        return False, -1
    core = len(water.ice(as_mols(x))[1])
    ok = core < water.CORE if mode == "free" else core >= water.CORE
    return ok, core


def donors(m):
    """hb[i][k] = acceptor of H number k (1 or 2) of molecule i, or -1. Same criterion as water.bonds."""
    o = m[:, 0]
    hb = [[-1, -1] for _ in range(n)]
    for i in range(n):
        near = np.nonzero(np.linalg.norm(o - o[i], axis=1) < water.NEAR)[0]
        for k in (1, 2):
            h = m[i, k]
            u = (o[i] - h) / np.linalg.norm(o[i] - h)
            best = None
            for j in near:
                if j == i:
                    continue
                v = (o[j] - h) / np.linalg.norm(o[j] - h)
                c = u @ v
                if c < -math.cos(math.radians(30)) and (best is None or c < best[0]):
                    best = (c, int(j))
            if best:
                hb[i][k - 1] = best[1]
    return hb


def loop(x):
    m = np.asarray(x).reshape(n, 3, 3).copy()
    hb = donors(m)
    for _ in range(30):
        path, hk, cyc = [rng.randrange(n)], [], -1
        for _ in range(40):
            cur = path[-1]
            ks = [k for k in (0, 1) if hb[cur][k] >= 0]
            if not ks:
                break
            k = rng.choice(ks)
            nx = hb[cur][k]
            hk.append(k)
            if nx in path:
                cyc = path.index(nx)
                break
            path.append(nx)
        if cyc < 0 or len(path) - cyc < 3:
            continue
        L, new, ok = len(path) - cyc, m.copy(), True
        for a in range(L):
            i, prev, k = path[cyc + a], path[cyc + (a + L - 1) % L], hk[cyc + a]
            o = m[i, 0]
            hk_vec, ho_vec = m[i, 1 + k] - o, m[i, 2 - k] - o
            other = ho_vec / np.linalg.norm(ho_vec)
            toprev = (m[prev, 0] - o) / np.linalg.norm(m[prev, 0] - o)
            if other @ toprev > 0.8:
                ok = False
                break
            theta = math.acos(np.clip(hk_vec @ ho_vec / np.linalg.norm(hk_vec) / np.linalg.norm(ho_vec), -1, 1))
            perp = other - toprev * (other @ toprev)
            perp /= np.linalg.norm(perp)
            new[i, 1 + k] = o + np.linalg.norm(hk_vec) * toprev
            new[i, 2 - k] = o + np.linalg.norm(ho_vec) * (math.cos(theta) * toprev + math.sin(theta) * perp)
        if ok:
            return new.ravel(), L
    return None, 0


def turn(x):
    m = np.asarray(x).reshape(n, 3, 3).copy()
    for _ in range(1 + (rng.random() < 0.4)):
        i = rng.randrange(n)
        axis = np.array([rng.gauss(0, 1) for _ in range(3)])
        axis /= np.linalg.norm(axis)
        ang = math.pi / 3 + rng.random() * 2 * math.pi / 3
        kx = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
        rot = np.eye(3) + math.sin(ang) * kx + (1 - math.cos(ang)) * kx @ kx
        m[i, 1:] = (m[i, 1:] - m[i, 0]) @ rot.T + m[i, 0]
    return m.ravel(), 0


t0 = time.time()
x, e, f = relax(mbpol.flat(mols))
ok, core = valid(x)
best_x, best_e = x.copy(), e
log = open(prefix + ".log", "w")
print(f"start {start} E={e:.4f} maxg={f:.3g} core={core} valid={ok} mode={mode} seed={seed} kT={kT} calls={calls[0]}", file=log, flush=True)
step = 0
while time.time() - t0 < seconds:
    step += 1
    kind = "loop" if rng.random() < 0.7 else "turn"
    trial, L = loop(x) if kind == "loop" else turn(x)
    if trial is None:
        print(f"{step} {kind} no-ring", file=log, flush=True)
        continue
    c0 = calls[0]
    y, ey, fy = relax(trial)
    ok, core = valid(y)
    acc = ok and (ey <= e or rng.random() < math.exp(-(ey - e) / kT))
    if acc:
        x, e = y, ey
    if ok and ey < best_e - 1e-3:
        best_x, best_e = y.copy(), ey
        water.write(prefix + ".xyz", as_mols(best_x), f"model=mb-pol n={n} E={best_e:.4f} kJ/mol from={Path(start).name} seed={seed} step={step}")
    print(f"{step} {kind} L={L} E={ey:.4f} maxg={fy:.3g} core={core} valid={ok} acc={acc} cur={e:.4f} best={best_e:.4f} calls={calls[0]-c0} t={time.time()-t0:.0f}", file=log, flush=True)
if not Path(prefix + ".xyz").exists():
    water.write(prefix + ".xyz", as_mols(best_x), f"model=mb-pol n={n} E={best_e:.4f} kJ/mol from={Path(start).name} seed={seed} step=0")
print(f"done steps={step} best={best_e:.4f} t={time.time()-t0:.0f}", file=log, flush=True)
system.close()
