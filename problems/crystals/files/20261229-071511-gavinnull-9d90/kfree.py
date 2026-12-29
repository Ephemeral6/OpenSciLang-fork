"""Exact ceilings E(d) of the rescaled two-point dual measure (cert-R36.json of record 20261227-031208-gavinnull-13c8,
multiplied by its lam) whose support starts just above d.  F > 0 is scale invariant (F_c(k) = F(ck)), so one exact
positivity check (prove.py on s1019.json) covers every d.  Prints E(d) rounded up and the crossing with HCP.
usage: python kfree.py cert-R36.json
"""
import sys, json
from fractions import Fraction as Fr

HCP_LOW = Fr('-8.6110704593713856049165582682')   # lower end of the HCP interval of lj-hcp-profile

c = json.load(open(sys.argv[1]))
R, D, lam, h = Fr(c['R']), Fr(c['D']), Fr(c['lam']), Fr(c['h'])
sh = list(zip(map(Fr, c['radii']), map(Fr, c['weights'])))
rp = list(zip(map(Fr, c['ramp_ends']), map(Fr, c['ramp_coef'])))
def A(n):
    s = sum(w*r**-n for r, w in sh)
    s += sum(a*(2/h)*(b**(2 - n) - (b - h)**(2 - n))/(2 - n) for b, a in rp)
    return s + D*R**(3 - n)/(n - 3)
A6, A12 = A(6), A(12)
supp = min([r for r, w in sh if w > 0] + [b - h for b, a in rp if a > 0])
GAP = Fr(1, 10**6)
def E(d):
    s = (d + GAP)/supp
    return lam*(A12*s**-12 - 2*A6*s**-6)/2
def up(x, n=9):
    q = 10**n; v = -((-x.numerator*q)//x.denominator)
    return ('-' if v < 0 else '') + f'{abs(v)//q}.{abs(v) % q:0{n}d}'
print(f'support of cert-R36 starts at {supp}; scaled support starts at d + {GAP}')
for d in ['0.97', '1', '1.01', '1.017', '1.018', '1.019']:
    print(f'd = {d:6s}  E(d) <= {up(E(Fr(d)))}   below HCP: {E(Fr(d)) < HCP_LOW}')
lo, hi = Fr(1), Fr(103, 100)
for _ in range(40):
    m = (lo + hi)/2
    if E(m) < HCP_LOW: lo = m
    else: hi = m
def dn(x, n=9):
    q = 10**n; v = (x.numerator*q)//x.denominator
    return f'{v//q}.{v % q:0{n}d}'
lo9 = Fr(dn(lo))
assert E(lo9) < HCP_LOW
# E(d) itself is not monotone (it rises above HCP again for small d); the all-smaller-d statement is for L_d,
# which is non-decreasing in d and satisfies L_d <= E(d).
print(f'E({dn(lo)}) < HCP, so L_d < HCP for all d <= {dn(lo)} (L_d non-decreasing); '
      f'crossing of E(d) with HCP in [{dn(lo)}, {up(hi)}] (bisection on exact values)')
