"""Part 4: an independent, short basin-hopping search with equal budgets on both sides (own moves, own relaxer).
Each chain starts from one representative and runs for a fixed wall time. Moves: reorient 1-3 molecules at random,
move one weakly bound (< 4 neighbours) molecule to a new surface site, or shake all molecules slightly.
Each trial is relaxed (gtol 1e-4), classified (default CHILL+, core >= 10), accepted by Metropolis at kT = 1.5 kJ/mol.
Best structure of each class seen by each chain is written out.
usage: python hop_search.py MODEL SECONDS NCHAIN START_I.xyz START_U.xyz OUTDIR"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import sys, time, json
import numpy as np
from multiprocessing import Pool
from scipy.spatial.transform import Rotation
import w4p

KT = 1.5


def neighbours(o, cut=3.5):
    D = np.linalg.norm(o[:, None] - o[None], axis=2)
    np.fill_diagonal(D, np.inf)
    return (D < cut).sum(1), D


def propose(o, R, rng):
    o, R = o.copy(), R.copy()
    kind = rng.choice(['reorient', 'hop', 'shake'], p=[0.5, 0.3, 0.2])
    n = len(o)
    if kind == 'reorient':
        for i in rng.choice(n, size=rng.integers(1, 4), replace=False):
            R[i] = Rotation.random(random_state=rng).as_matrix() @ R[i]
    elif kind == 'hop':
        cnt, D = neighbours(o)
        weak = np.where(cnt < 4)[0]
        i = rng.choice(weak if len(weak) else np.arange(n))
        com = o.mean(0)
        for _ in range(200):
            j = rng.choice(np.where(cnt < 4)[0]) if len(weak) else rng.integers(n)
            if j == i:
                continue
            v = rng.normal(size=3); v /= np.linalg.norm(v)
            if (o[j] - com) @ v < 0:
                v = -v
            p = o[j] + 2.8 * v
            dmin = np.min(np.linalg.norm(np.delete(o, i, 0) - p, axis=1))
            if dmin > 2.55:
                o[i] = p
                R[i] = Rotation.random(random_state=rng).as_matrix()
                break
    else:
        o += rng.normal(scale=0.1, size=o.shape)
        R = w4p.expm_so3(rng.normal(scale=0.15, size=o.shape)) @ R
    return o, R, kind


def chain(args):
    model, seconds, path, side, seed, outdir = args
    rng = np.random.default_rng(seed)
    c, x = w4p.read_xyz(path)[0]
    o, R = w4p.frames_from_atoms(x)
    o, R, e, _ = w4p.relax(o, R, model, gtol=1e-4)
    cur = (o, R, e)
    best = {}
    core = len(w4p.chill(o)[1])
    best[core >= 10] = (e, core, o, R, 0)
    t0, step, log = time.time(), 0, []
    while time.time() - t0 < seconds:
        step += 1
        o2, R2, kind = propose(cur[0], cur[1], rng)
        try:
            o2, R2, e2, g = w4p.relax(o2, R2, model, gtol=1e-4, rounds=2)
        except Exception as exc:  # keep going; count failures
            log.append(('fail', kind, str(exc)[:40]))
            continue
        D = np.linalg.norm(o2[:, None] - o2[None], axis=2); np.fill_diagonal(D, np.inf)
        if not np.isfinite(e2) or D.min() < 2.3 or g > 1e-2:
            log.append(('reject-invalid', kind))
            continue
        core2 = len(w4p.chill(o2)[1])
        cls = core2 >= 10
        if cls not in best or e2 < best[cls][0]:
            best[cls] = (e2, core2, o2, R2, step)
        if e2 < cur[2] or rng.random() < np.exp(-(e2 - cur[2]) / KT):
            cur = (o2, R2, e2)
        log.append((kind, round(e2, 4), core2))
    out = dict(model=model, start=side, seed=seed, steps=step, seconds=time.time() - t0,
               best={('i' if k else 'u'): dict(E=v[0], core=v[1], step=v[4]) for k, v in best.items()},
               moves={k: sum(1 for l in log if l[0] == k) for k in ('reorient', 'hop', 'shake', 'fail', 'reject-invalid')})
    for k, v in best.items():
        oo, RR = v[2], v[3]
        oo, RR, ee, gg = w4p.relax(oo, RR, model, gtol=1e-7)
        core3 = len(w4p.chill(oo)[1])
        out['best']['i' if k else 'u'].update(E_tight=ee, gmax=gg, core_tight=core3)
        xyz = w4p.atoms_from_frames(oo, RR)
        with open(f'{outdir}/{model}-{side}-s{seed}-{"i" if k else "u"}.xyz', 'w') as f:
            f.write(f'{450}\nmodel={model} E={ee:.7f} core={core3} start={side} seed={seed}\n')
            for mol in xyz:
                for name, p in zip('OHH', mol):
                    f.write(f'{name} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}\n')
    return out


def main():
    model, seconds, nchain, pi, pu, outdir = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5], sys.argv[6]
    os.makedirs(outdir, exist_ok=True)
    tasks = []
    for s in range(nchain):
        tasks.append((model, seconds, pi, 'from-i', 100 + s, outdir))
        tasks.append((model, seconds, pu, 'from-u', 200 + s, outdir))
    with Pool(len(tasks)) as p:
        res = p.map(chain, tasks, chunksize=1)
    for r in res:
        print(json.dumps(r))
    for cls in ('i', 'u'):
        cand = [(r['best'][cls]['E_tight'], r['start'], r['seed'], r['best'][cls]['core_tight']) for r in res if cls in r['best']]
        print(cls, 'lowest over all chains:', min(cand) if cand else None)


if __name__ == '__main__':
    main()
