"""Part 2: independent rebuild of the public 150-molecule pool.
Reads every 150-molecule frame in the given XYZ files (other authors' public attachments; ice-150-search excluded),
removes exact duplicates, projects to the rigid model shape, relaxes each frame in all three models with w4p.relax,
classifies (default CHILL+, core >= 10) and prints the lowest energy per model and class.
usage: python public_pool.py LISTFILE NPROC > pool.txt   (LISTFILE: one 'label<TAB>path' per line)"""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import sys, json
import numpy as np
from multiprocessing import Pool
import w4p

MODELS = ['tip4p', 'tip4p-2005', 'tip4p-ice']


def job(args):
    label, k, x, m = args
    o, R = w4p.frames_from_atoms(x)
    o2, R2, e, gmax = w4p.relax(o, R, m)
    kinds, core, _, _ = w4p.chill(o2)
    _, cs, _, _ = w4p.chill(o2, strict=True)
    return dict(label=label, frame=k, model=m, E=e, gmax=gmax, core=len(core), core_strict=len(cs))


def main():
    lst, nproc = sys.argv[1], int(sys.argv[2])
    frames, seen = [], {}
    for line in open(lst, encoding='utf-8'):
        if not line.strip():
            continue
        label, path = line.rstrip('\n').split('\t')
        for k, (c, x) in enumerate(w4p.read_xyz(path)):
            if x.shape[0] != 150:
                continue
            key = tuple(np.round(x[:, 0].ravel(), 4))
            if key in seen:
                print(f'# duplicate: {label}#{k} == {seen[key]}')
                continue
            seen[key] = f'{label}#{k}'
            frames.append((label, k, x))
    print(f'# unique 150-molecule frames: {len(frames)}')
    tasks = [(l, k, x, m) for (l, k, x) in frames for m in MODELS]
    with Pool(nproc) as p:
        res = p.map(job, tasks, chunksize=1)
    for r in res:
        print(json.dumps(r))
    print('\n# lowest per model and class (default CHILL+, core>=10); gmax = largest gradient component after relaxation')
    for m in MODELS:
        rr = [r for r in res if r['model'] == m]
        u = min((r for r in rr if r['core'] < 10), key=lambda r: r['E'])
        i = min((r for r in rr if r['core'] >= 10), key=lambda r: r['E'])
        print(f"{m:11s} u {u['E']:.4f} ({u['core']}) {u['label']}#{u['frame']} | i {i['E']:.4f} ({i['core']}) {i['label']}#{i['frame']} | G {i['E'] - u['E']:+.3f}")


if __name__ == '__main__':
    main()
