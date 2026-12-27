"""Energy (water.py), ice core and its composition (Ih / Ic molecules in the largest CHILL+ group) of each structure.

  python analyze.py FILE...
"""
import sys
import water

print("file | E (kJ/mol) | core | Ih in core | Ic in core | Ih total | Ic total | hydrogen bonds")
for path in sys.argv[1:]:
    for model, mols in water.read(path):
        r = water.report(mols, model)
        mols = [water.rigid(m)[0] for m in mols]
        kind, core = water.ice(mols)
        ih = sum(kind[i] == "Ih" for i in core)
        print(f"{path} | {r['energy']:.4f} | {len(core)} | {ih} | {len(core) - ih} | {r['Ih']} | {r['Ic']} | {r['bonds']}" + "".join(f" | NOT VALID: {e}" for e in r["errors"]))
