"""Negative controls: perturbed copies of a certificate that the checkers must reject.
usage: python negctl.py verify513.py cert.json
  lam_up : lam * (1 + 1e-6)      (min F is about 1e-7 at the tightest frequency, so F < 0 there)
  w_up   : all weights and ramp coefficients * 1.001
Each copy is passed to check513.py-style routines; a rejection (ValueError) is the expected outcome.
"""
import importlib.util, json, sys
from fractions import Fraction as Q

spec = importlib.util.spec_from_file_location('verify513', sys.argv[1])
v513 = importlib.util.module_from_spec(spec); spec.loader.exec_module(v513)
d = json.load(open(sys.argv[2]))
R = int(Q(d['R']))

def scaled(key, f):
    return [str(Q(x)*f) for x in d[key]]

cases = {
    'lam_up': dict(d, lam=str(Q(d['lam'])*Q(1000001, 1000000))),
}
f = Q(1001, 1000)
cases['w_up'] = dict(d, weights=scaled('weights', f), ramp_coef=scaled('ramp_coef', f))
for name, c in cases.items():
    raw = json.dumps(c).encode()
    try:
        v = v513.decode(raw, R)
    except ValueError as e:      # w_up breaks the 2^-40 dyadic grid; round down to the grid instead
        for key in ('weights', 'ramp_coef'):
            c[key] = [str(Q(int(Q(x)*2**40), 2**40)) for x in c[key]]
        v = v513.decode(json.dumps(c).encode(), R)
    if name == 'lam_up' and len(sys.argv) > 3:    # exact witness frequency: F < 0 rigorously
        y = v513.direct(v, Q(sys.argv[3]))
        print(f'{name}: F({sys.argv[3]}) in {v513.show(y, 15)}  (strictly negative: {y[1] < 0})')
    try:
        if v.origin() <= 0:
            raise ValueError('F(0) <= 0')
        v513.spectrum(v, Q(0))
        print(f'{name}: ACCEPTED (control failed)')
    except ValueError as e:
        print(f'{name}: rejected as expected: {e}')
