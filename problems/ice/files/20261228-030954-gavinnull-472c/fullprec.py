"""Full-precision energies: water.py report() (rigidified) vs my energy with and without rigidification."""
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])  # directory holding the topic's water.py and recompute.py
import water, recompute

root = Path(sys.argv[2])
for f in ["r2/n140-ice-B-s2.xyz", "r2/n140-ice-C-s2.xyz", "r2/n160-noice-B-s2.xyz", "tip4p-2005-n150-ice-from-tip4p.xyz", "tip4p-n150-noice.xyz"]:
    model, mols = next(water.read(root / f))
    ew = water.report(mols, model)["energy"]
    m_model, m = recompute.read_xyz(root / f)
    raw = recompute.energy_forces(m, m_model)[0]
    rig = recompute.energy_forces(recompute.rigidify(m)[0], m_model)[0]
    print(f"{f:40s} water.py {ew:.6f}  mine-rigid {rig:.6f}  mine-unrigidified {raw:.6f}")
