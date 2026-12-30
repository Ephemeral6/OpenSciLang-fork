"""Exclusion lemmas outside the compact region (lattice normalised so that lambda_1 = 1).

N(r) = #{x in L: 0 < |x| <= r} <= (2r+1)^3 - 1, hence
sum_{|x| >= r0} |x|^{-6} <= T(r0) = 16/r0^3 + 18/r0^4 + 36/(5 r0^5).
(A) lambda_2 >= 2:  R <= (2 zeta(6) + T(2))^2 / (2 zeta(12)).
(B) lambda_2 < 2 <= ... , lambda_3 >= 5/2: R <= (Y3(P) + T(5/2))^2 / Y6(P), P = plane lattice of the
    first two minima, Gram [[1, f], [f, b]], 1 <= b <= 4, 0 <= f <= 1/2; checked by 2-D interval
    branch and bound with outward rounding.
"""
import numpy as np
from flint import arb, ctx
from ivl import I, dn, up

ctx.prec = 128
RSTAR = 17.222


def T(r0):
    r0 = arb(r0)
    return 16/r0**3 + 18/r0**4 + arb(36)/(5*r0**5)


pi = arb.pi()
z6 = pi**6/945
z12 = 691*pi**12/638512875
RA = (2*z6 + T(2))**2/(2*z12)
print('(A) bound on R for lambda_2 >= 2:', RA, ' < RSTAR:', RA < RSTAR)

T25 = T(arb(5)/2)
T25I = I(dn(float(T25.upper())*0 + float(T25.lower())), up(float(T25.upper())))
print('T(5/2) =', T25)

K = 60
r = np.arange(-K, K+1)
M = np.array(np.meshgrid(r, r, indexing='ij')).reshape(2, -1).T
half = (M[:, 0] > 0) | ((M[:, 0] == 0) & (M[:, 1] > 0))
M = M[half].astype(float)
m1, m2 = M[:, 0], M[:, 1]


def ub_box(b, f):
    """b, f: I scalars (box). Upper bound of (Y3 + T(5/2))^2/Y6 over the box."""
    q = I(m1*m1) + I(m2*m2)*b + I(2*m1*m2)*f
    assert np.all(q.lo > 0)
    q3lo = q.lo**3
    # sum of q^-3 (upper) : terms 1/q_lo^3 with outward rounding, then summation error bound
    t3 = up(1.0/dn(dn(q.lo*q.lo)*q.lo))
    t6 = dn(1.0/up(up(up(q.hi*q.hi)*q.hi)**2))
    n = len(t3)
    g = (n + 2)*2.0**-53*1.01
    Y3 = up(2*up(np.sum(t3)*(1 + 2*g)))
    Y6 = dn(2*dn(np.sum(t6)*(1 - 2*g)))
    s2 = ((b - 1.0)*0.5).sq() + f.sq()
    s2 = I(np.maximum(s2.lo, 0.0), s2.hi)     # sum of squares is >= 0
    lam = (1.0 + b)*0.5 - s2.sqrt()
    mu = lam.lo
    assert mu > 0
    tail = up(up(8.0/dn(dn(dn(mu*mu)*mu)*0.999999))/(4.0*K**4))*(1 + 1e-12)
    Y3I = I(Y3) + I(tail)
    return ((Y3I + T25I).sq()/I(Y6)).hi


boxes = [(1 + 0.25*i, 1.25 + 0.25*i, 0.125*j, 0.125*(j+1)) for i in range(12) for j in range(4)]
worst = 0
nbox = 0
while boxes:
    b0, b1, f0, f1 = boxes.pop()
    u = ub_box(I(b0, b1), I(f0, f1))
    nbox += 1
    if u < RSTAR:
        worst = max(worst, u)
    else:
        bm, fm = (b0+b1)/2, (f0+f1)/2
        boxes += [(b0, bm, f0, fm), (bm, b1, f0, fm), (b0, bm, fm, f1), (bm, b1, fm, f1)]
print('(B) boxes:', nbox, ' max upper bound of R:', worst, ' < RSTAR:', worst < RSTAR)
