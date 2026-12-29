"""Rigorous (Arb) compactness lemma for the free-scale Bravais problem.
Let L be a lattice with successive minima l1 <= l2 <= l3, scaled so l1 = 1, and
R(L) = E(L,3)^2/E(L,6) (scale invariant; free-scale energy = -R/2).
Packing tail: points of L are 1-separated, so #{p: 0<|p|<=r} <= (2r+1)^3 - 1 and
  sum_{|p|>=r0} |p|^-6 <= int_{r0}^inf 6 r^-7 ((2r+1)^3-1) dr = 16/r0^3 + 18/r0^4 + 36/(5 r0^5) =: T(r0).
(A) l2 >= 2:  E(L,3) <= 2 zeta(6) + T(2),  E(L,6) >= 2 zeta(12).
(B) l2 < 2, l3 >= 5/2:  with the plane lattice P spanned by the first two minima (Gram [[1,f],[f,b]],
    1<=b<=4, 0<=f<=1/2 after a sign change),  E(L,3) <= Y3(P) + T(5/2),  E(L,6) >= Y6(P).
    Checked by 2D branch and bound over (b,f)."""
from flint import arb, ctx
import numpy as np

ctx.prec = 120
RF_LOW = arb("17.2204003134")   # < 2*8.6102001567037813 (cert_fcc.py)

def T(r0):
    r0 = arb(r0)
    return 16 / r0**3 + 18 / r0**4 + arb(36) / 5 / r0**5

z6, z12 = arb(6).zeta(), arb(12).zeta()
RA = (2 * z6 + T(2)) ** 2 / (2 * z12)
print("(A) l2 >= 2 :  R <=", RA.str(10, radius=True), " < RF_low:", bool(RA < RF_LOW))

K = 14
r = np.arange(-K, K + 1)
N = np.array(np.meshgrid(r, r, indexing="ij")).reshape(2, -1).T
N = N[np.any(N != 0, 1)]
TB = T(arb(5) / 2)

def Rup(b0, b1, f0, f1):
    """upper bound of (Y3 + TB)^2 / Y6 over the box; endpoints are exact dyadics."""
    y3 = arb(0); y6 = arb(0)
    for n1, n2 in N:
        n1, n2 = int(n1), int(n2)
        cf = 2 * n1 * n2
        qmin = n1 * n1 + b0 * n2 * n2 + (cf * f0 if cf > 0 else cf * f1)
        qmax = n1 * n1 + b1 * n2 * n2 + (cf * f1 if cf > 0 else cf * f0)
        y3 += arb(qmin) ** -3
        y6 += arb(qmax) ** -6
    lam = (arb(b0) - arb(f1) ** 2) / (1 + arb(b1))      # lambda_min >= det/trace
    tail = 2 / lam**3 / arb(K) ** 4                      # sum_{k>K} 8k (lam k^2)^-3
    return (y3 + tail + TB) ** 2 / y6

boxes = [(1.0, 4.0, 0.0, 0.5)]
done = 0; worst = arb(0)
while boxes:
    b0, b1, f0, f1 = boxes.pop()
    u = Rup(b0, b1, f0, f1)
    if u < RF_LOW:
        done += 1
        if u.upper() > worst.upper():
            worst = u
        continue
    if b1 - b0 >= 4 * (f1 - f0):
        m = (b0 + b1) / 2; boxes += [(b0, m, f0, f1), (m, b1, f0, f1)]
    else:
        m = (f0 + f1) / 2; boxes += [(b0, b1, f0, m), (b0, b1, m, f1)]
    if done + len(boxes) > 100000:
        raise SystemExit("too many boxes")
print("(B) l2 < 2, l3 >= 5/2 : %d boxes, all with R < RF_low; largest upper bound %s" % (done, worst.str(10, radius=True)))
