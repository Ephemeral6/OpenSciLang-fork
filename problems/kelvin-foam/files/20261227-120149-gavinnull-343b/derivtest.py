import sys, numpy as np
sys.path.insert(0, '.')
from foamcheck import area_derivs, det_derivs, Foam
import json
rng = np.random.default_rng(1)
P = rng.normal(size=(5,3,3))
for fn in (area_derivs, det_derivs):
    out = fn(P); f0, g, H = out[0], out[1], out[2]
    h = 1e-6; ge = np.zeros_like(g); He = np.zeros_like(H)
    for c in range(9):
        dP = np.zeros((5,9)); dP[:,c] = h; dP = dP.reshape(5,3,3)
        op, om = fn(P+dP), fn(P-dP)
        ge[:,c] = (op[0]-om[0])/(2*h); He[:,:,c] = (op[1]-om[1])/(2*h)
    print(fn.__name__, 'grad err', np.abs(g-ge).max(), 'hess err', np.abs(H-He).max())
# global gradient/Jacobian check on kelvin m=2 at perturbed state
d = json.load(open('data/kelvin_flat.json')); foam = Foam(d, 2)
q = foam.q0 + 1e-2*rng.normal(size=len(foam.q0)); lam = rng.normal(size=foam.n)
ev = foam.evaluate(q, lam, hess=True)
v = rng.normal(size=len(q)); h=1e-6
ep, em = foam.evaluate(q+h*v, lam), foam.evaluate(q-h*v, lam)
print('dF', (ep['F']-em['F'])/(2*h), ev['gradF']@v)
print('dV', np.abs((ep['V']-em['V'])/(2*h) - ev['J']@v).max())
gl = lambda e: e['gradF'] - e['J'].T@lam
print('dHL', np.abs((gl(ep)-gl(em))/(2*h) - ev['HL']@v).max(), np.abs(ev['HL']@v).max())
