"""Round the floating LP output of capmap.py to an exact certificate for prove.py.
Grid points (radii, ramp ends, R, h, envelope ends) become exact decimals; every coefficient is multiplied by
(1 - shrink) and rounded down to a multiple of 2^-44.  With a signed envelope this can raise the envelope mass;
prove.py re-checks int phi dnu <= K0 exactly.
usage: python rounding.py lp.json cert.json [--shrink 1e-6]
"""
import argparse, json
from fractions import Fraction as Fr

ap = argparse.ArgumentParser(); ap.add_argument('lp'); ap.add_argument('out')
ap.add_argument('--shrink', type=float, default=1e-6)
a = ap.parse_args()
d = json.load(open(a.lp))
Q = 2**44
s = 1 - Fr(a.shrink).limit_denominator(10**12)
def dec(x): return Fr(repr(round(x, 6)))
cut = 1e-10*max(d['weights'] + d['ramp_coef'])
def down(x): return Fr(int(Fr(x)*s*Q), Q) if x > cut else Fr(0)
out = dict(R=str(dec(d['R'])), D=str(down(d['D'])), K0=str(Fr(d['K0']).limit_denominator(1000)),
           env=[[str(dec(lo)), str(dec(hi)), str(Fr(w).limit_denominator(1000))] for lo, hi, w in d['env']],
           radii=[], weights=[], ramp_ends=[], ramp_coef=[], ramp_h=[])
for r, w in zip(d['radii'], d['weights']):
    q = down(w)
    if q > 0: out['radii'].append(str(dec(r))); out['weights'].append(str(q))
for b, c, hh in zip(d['ramp_ends'], d['ramp_coef'], d['ramp_h']):
    q = down(c)
    if q > 0: out['ramp_ends'].append(str(dec(b))); out['ramp_coef'].append(str(q)); out['ramp_h'].append(str(dec(hh)))
json.dump(out, open(a.out, 'w'), indent=0)
print(f"{a.out}: shells {len(out['radii'])} ramps {len(out['ramp_ends'])} LP value {d['E']:.9f}")
