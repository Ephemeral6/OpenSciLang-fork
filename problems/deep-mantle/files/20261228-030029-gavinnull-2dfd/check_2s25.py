import sys
import numpy as np
sys.path.insert(0, '.')
import nm
CMB = 3480.0
for iso in (False, True):
    mod = nm.Model(5398e-6, iso=iso)
    for f, vec, P in mod.solve(25, 5330e-6, 5470e-6):
        fld = mod.fields(25, vec, P)
        ek = mod.rho * (fld['U'] ** 2 + fld['V'] ** 2) * mod.rq ** 2 * mod.wq
        near = np.abs(mod.rq_km - CMB) < 300
        um = (mod.rq_km > 5701) & (mod.rq_km < 6371)
        print('iso' if iso else 'TI ', 'f=%.3f' % (f * 1e6), 'KE(CMB+-300)=%.3f KE(r>5701)=%.3f' % (ek[near].sum(), ek[um].sum()))
