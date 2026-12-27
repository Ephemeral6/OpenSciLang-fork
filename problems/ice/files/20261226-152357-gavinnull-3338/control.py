"""Positive control: CHILL+ classes of the unrelaxed, as-built crystallites.

  for n in 150 175; do for p in ih ic isd; do for s in sphere prism plate; do python build.py $n $p $s 1 2026 out; done; done; done
  python control.py WATER_PY_DIR out
"""
import collections, glob, os, sys
sys.path.insert(0, sys.argv[1])
import water

for path in sorted(glob.glob(os.path.join(sys.argv[2], "*.xyz"))):
    for model, mols in water.read(path):
        mols = [water.rigid(m)[0] for m in mols]
        kind, core = water.ice(mols)
        c = collections.Counter(kind)
        print(f"{os.path.basename(path)} Ih {c['Ih']} Ic {c['Ic']} core {len(core)} (Ih {sum(kind[i] == 'Ih' for i in core)})")
