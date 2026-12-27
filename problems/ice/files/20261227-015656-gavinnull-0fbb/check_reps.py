"""Part 1: the nine representative files of ice-150-search, with the independent evaluator w4p.py.
usage: python check_reps.py DIR_WITH_XYZ  > reps.txt"""
import sys, json
import numpy as np
import w4p

D = sys.argv[1]
MODELS = ['tip4p', 'tip4p-2005', 'tip4p-ice']
TAG = {'tip4p': 'tip4p', 'tip4p-2005': 'tip4p-2005', 'tip4p-ice': 'tip4p-ice'}
SIDES = ['i', 'u', 'flip-u']
rng = np.random.default_rng(1)
out = {}


def load(m, side):
    c, x = w4p.read_xyz(f'{D}/{m}-n150-{side}.xyz')[0]
    assert w4p.model_of(c) == m and x.shape == (150, 3, 3)
    o, R = w4p.frames_from_atoms(x)
    proj = np.abs(w4p.atoms_from_frames(o, R) - x).max()
    return c, o, R, proj


# gradient self-test (finite differences on generalised coordinates)
c, o, R, _ = load('tip4p', 'i')
sysr = w4p.Rigid(o, R, 'tip4p')
x0 = rng.normal(scale=0.02, size=900)
e0, g0 = sysr.fg(x0)
dirn = rng.normal(size=900); dirn /= np.linalg.norm(dirn)
h = 1e-5
fd = (sysr.fg(x0 + h * dirn)[0] - sysr.fg(x0 - h * dirn)[0]) / (2 * h)
print(f'gradient self-test: analytic {g0 @ dirn:.8f} finite-diff {fd:.8f}')

for m in MODELS:
    for side in SIDES:
        c, o, R, proj = load(m, side)
        e, g = w4p.tangent_gradient(o, R, m)
        kinds, core, dm, cm = w4p.chill(o)
        _, core_s, dms, cms = w4p.chill(o, strict=True)
        nb = w4p.hbonds(o, R)
        stated = float([w for w in c.split() if w.startswith('E=')][0][2:])
        # own relaxation
        o2, R2, e2, gmax2 = w4p.relax(o, R, m)
        disp = np.abs(o2 - o).max()
        k2, core2, _, _ = w4p.chill(o2)
        r = dict(file=f'{m}-n150-{side}.xyz', E_file=stated, E=e, dE_stated=e - stated, proj=proj,
                 gmax=np.abs(g).max(), Ih=kinds.count('Ih'), Ic=kinds.count('Ic'), core=len(core),
                 core_strict=len(core_s), dist_margin=dm, corr_margin=cm, hbonds=nb,
                 E_relaxed=e2, dE_relax=e2 - e, gmax_relaxed=gmax2, maxOshift=disp,
                 core_relaxed=len(core2), same_members=core2 == core)
        out[(m, side)] = r
        print(json.dumps(r))
        sys.stdout.flush()

print('\nG = E(i) - E(u) in each model (own evaluator, file coordinates)')
for m in MODELS:
    gi = out[(m, 'i')]['E']
    print(f"{m:11s} first table G = {gi - out[(m, 'u')]['E']:+.6f}   updated (flip-u) G = {gi - out[(m, 'flip-u')]['E']:+.6f}")

# negative controls
print('\nnegative controls')
for m in MODELS:
    c, o, R, _ = load(m, 'i')
    e = w4p.energy(o, R, m)
    for amp in (0.01, 0.03):
        rises = []
        for t in range(5):
            o2 = o + rng.normal(scale=amp, size=o.shape)
            w = rng.normal(scale=amp, size=o.shape)
            R2 = w4p.expm_so3(w) @ R
            rises.append(w4p.energy(o2, R2, m) - e)
        print(f'{m} perturb {amp} A/rad: min rise {min(rises):.4f}  (all positive: {min(rises) > 0})')
# wrong Coulomb constant (Ephemeral6's 1389.35457) and swapped models
c, o, R, _ = load('tip4p', 'i')
w4p.COUL = 1389.35457
print('tip4p i with k=1389.35457:', w4p.energy(o, R, 'tip4p'))
w4p.COUL = 1389.3526
for m in MODELS:
    print(f'tip4p-n150-i.xyz evaluated (unrelaxed) as {m}: {w4p.energy(o, R, m):.4f}')
# classification control: cutoff 3.4/3.6 and strict
for m in MODELS:
    for side in SIDES:
        c, o, R, _ = load(m, side)
        res = []
        for cut in (3.3, 3.4, 3.6):
            res.append((cut, len(w4p.chill(o, cutoff=cut)[1])))
        print(m, side, 'core vs cutoff', res)
