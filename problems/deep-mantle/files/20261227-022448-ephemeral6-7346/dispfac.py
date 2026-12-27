# dispersion-consistent normalisation factor 1/(1 - dV2/dln(omega) / (2 omega^2 T2)), by numerical
# differentiation of the condensed stiffness in omega (TI=1 for the main model)
import json, numpy as np, dkern as D, modes as M
els = D.mesh(); out = {}
for name, l, f0 in D.MODES:
    E = M.Earth(els); f = E.solve(l, f0); om = E.omega; x = E.x.copy()
    K, Mm, iu = E.assemble(l, om); xu = x[iu]; T2 = xu @ Mm @ xu
    d = 1e-4
    Kp = E.assemble(l, om * (1 + d))[0]; Km = E.assemble(l, om * (1 - d))[0]
    dV = (xu @ Kp @ xu - xu @ Km @ xu) / (2 * d)
    fac = 1 / (1 - dV / (2 * om**2 * T2))
    out[name] = fac; print(name, '%.6f' % fac, flush=True)
json.dump(out, open('dispfac_%s.json' % ('ti' if M.USE_TI else 'iso'), 'w'), indent=1)
