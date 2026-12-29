"""Scale the two-point dual certificate cert-R36.json (record 20261227-031208-gavinnull-13c8) to support |x| > d.

nu_c(A) = nu(A/c): shell radii, ramp ends, h and R are multiplied by c, ramp coefficients by 1/c, the outer density by c^-3, so that
F_c(k) = F(ck) and positivity is unchanged; all coefficients are multiplied by lam*m (m = optional factor).
The output is in the format of prove.py with env = (0, d] weight 1 and K0 = 0 (no mass at distance <= d).
usage: python scale_cert.py cert-R36.json d out.json [--gap 1/1000000] [--m 1]
"""
import argparse, json
from fractions import Fraction as Fr

ap = argparse.ArgumentParser(); ap.add_argument('cert'); ap.add_argument('d'); ap.add_argument('out')
ap.add_argument('--gap', default='1/1000000'); ap.add_argument('--m', default='1')
a = ap.parse_args()
c = json.load(open(a.cert))
R, D, lam, h = Fr(c['R']), Fr(c['D']), Fr(c['lam']), Fr(c['h'])
rad = [Fr(x) for x in c['radii']]; wt = [Fr(x) for x in c['weights']]
be = [Fr(x) for x in c['ramp_ends']]; ac = [Fr(x) for x in c['ramp_coef']]
supp = min([r for r, w in zip(rad, wt) if w > 0] + [b - h for b, x in zip(be, ac) if x > 0])
d = Fr(a.d); s = (d + Fr(a.gap))/supp; m = lam*Fr(a.m)
out = dict(R=str(s*R), h=str(s*h), D=str(m*D/s**3), K0='0', env=[['0', str(d), '1']],
           radii=[str(s*r) for r in rad], weights=[str(m*w) for w in wt],
           ramp_ends=[str(s*b) for b in be], ramp_coef=[str(m*x/s) for x in ac])
json.dump(out, open(a.out, 'w'))
print(f'{a.out}: scale {float(s):.9f}, support starts at {float(s*supp):.9f} > d = {float(d)}, factor {float(m):.12f}')
