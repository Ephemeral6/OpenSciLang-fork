"""Part 7: tighten and check the lowest structure found by hop_search.py; transfer it to the other two models.
usage: python finalize_new.py IN.xyz OUTPREFIX REPDIR"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import sys
import numpy as np
import w4p

inp, pref, rep = sys.argv[1:4]
c, x = w4p.read_xyz(inp)[0]
o0, R0 = w4p.frames_from_atoms(x)


def write(path, o, R, model, e, core):
    X = w4p.atoms_from_frames(o, R)
    with open(path, 'w') as f:
        f.write(f'450\nmodel={model} n=150 E={e:.10f} kJ/mol core={core} source=independent-hop-search\n')
        for mol in X:
            for name, p in zip('OHH', mol):
                f.write(f'{name} {p[0]:.12f} {p[1]:.12f} {p[2]:.12f}\n')


def hessian(o, R, model):
    S = w4p.Rigid(o, R, model)
    H = np.zeros((900, 900))
    for k in range(900):
        d = np.zeros(900); d[k] = 1e-5
        H[:, k] = (S.fg(d)[1] - S.fg(-d)[1]) / 2e-5
    return S, (H + H.T) / 2


def hess_ev7(o, R, model):
    ev = np.linalg.eigvalsh(hessian(o, R, model)[1])
    return np.abs(ev[:6]).max(), ev[6]


def newton(o, R, model, steps=2):
    """Newton steps in the generalised coordinates, dropping the six smallest (rigid-motion) modes."""
    for _ in range(steps):
        S, H = hessian(o, R, model)
        e, g = S.fg(np.zeros(900))
        w, V = np.linalg.eigh(H)
        assert w[6] > 0, 'not a minimum'
        dx = -V[:, 6:] @ ((V[:, 6:].T @ g) / w[6:])
        o, R, _ = S.unpack(dx)
    e, g = w4p.tangent_gradient(o, R, model)
    return o, R, e, np.abs(g).max()


for model in ['tip4p-ice', 'tip4p', 'tip4p-2005']:
    o, R = o0, R0
    best = None
    for _ in range(8):  # repeated restarts of L-BFGS from the last point
        o, R, e, g = w4p.relax(o, R, model, gtol=1e-8)
        if best is not None and abs(best - e) < 1e-10 and g < 5e-6:
            break
        best = e
    o, R, e, g = newton(o, R, model)
    kinds, core, dm, cm = w4p.chill(o)
    _, cs, _, _ = w4p.chill(o, strict=True)
    z6, ev7 = hess_ev7(o, R, model)
    ci, oi = w4p.read_xyz(f'{rep}/{model}-n150-i.xyz')[0], None
    Ei = w4p.energy(*w4p.frames_from_atoms(ci[1]), model)
    Eu = min(w4p.energy(*w4p.frames_from_atoms(w4p.read_xyz(f'{rep}/{model}-n150-{s}.xyz')[0][1]), model) for s in ('u', 'flip-u'))
    print(f'{model}: E={e:.7f} gmax={g:.2e} Ih={kinds.count("Ih")} Ic={kinds.count("Ic")} core={len(core)} strict={len(cs)} '
          f'dist_margin={dm:.2e} corr_margin={cm:.2e} hbonds={w4p.hbonds(o, R)} zero-modes<= {z6:.1e} ev7={ev7:.4f} | '
          f'record ice rep {Ei:.7f} (new - rep = {e - Ei:+.6f}); lowest record ice-free {Eu:.7f}; G(new) = {e - Eu:+.6f}')
    write(f'{pref}-{model}.xyz', o, R, model, e, len(core))
    sys.stdout.flush()
