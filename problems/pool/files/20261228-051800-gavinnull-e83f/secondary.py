# Secondary counts, tungsten example and rounding-mode figures (independent recomputation).
import numpy as np
from fractions import Fraction as F
M = 255
v = np.arange(M + 1, dtype=np.int64)
A, lam, Lam = (x.ravel() for x in np.meshgrid(v, v, v, indexing="ij"))
L = lam + Lam; ok = L > 0
A, lam, Lam, L = A[ok], lam[ok], Lam[ok], L[ok]
S = A // L
p1, p2, p3 = S * lam, (A * lam) // L, A - S * Lam
n = A.size
print("cases", n)
print("p1!=p2", int((p1 != p2).sum()), round((p1 != p2).mean(), 4))
num1 = A * lam - p1 * L                      # error*L for p1
mx = num1 * 1 / L; top = mx.max()
idx = np.flatnonzero(np.isclose(mx, top))
print("p1 max err", F(int(num1[idx[0]]), int(L[idx[0]])), "argmax count", idx.size, [(int(A[i]), int(lam[i]), int(Lam[i])) for i in idx])
num2 = A * lam - p2 * L
k = int(np.argmax(num2 / L)); print("p2 max err", F(int(num2[k]), int(L[k])), (int(A[k]), int(lam[k]), int(Lam[k])))
print("S==0 & p2>=1", int(((S == 0) & (p2 >= 1)).sum()))
d = p3 - p1
print("p3!=p1", int((d != 0).sum()), round((d != 0).mean(), 4), "max", int(d.max()), "ties", int((d == d.max()).sum()), "d==A%L all", bool((d == A % L).all()))
g2 = A - p2 - (A * Lam) // L
print("closure p2 nonzero", int((g2 != 0).sum()), round((g2 != 0).mean(), 4), "range", int(g2.min()), int(g2.max()))
print("drop_le_emf p2<=A all", bool((p2 <= A).all()))
# tungsten (OpenStax Ex. 9.6 inputs; 12 V operating point is the record's illustrative value)
R0, al, dT = F(35, 100), F(45, 10000), 2830
Rh = R0 * (1 + al * dT); I = F(12) / Rh
print("Rh", Rh, float(Rh), "ratio", float(Rh / R0), "I", round(float(I), 5), "I*R0", round(float(I * R0), 5), "share", round(float(R0 / Rh), 5))
print("int kernel", round(float(I)) * round(float(Rh)), "rel", round((round(float(I)) * round(float(Rh)) - 12) / 12, 4))
# rounding modes for I=2.5 A, R=4.5 ohm
import math
print("exact", 2.5 * 4.5, "bankers", round(2.5) * round(4.5), "halfup", math.floor(2.5 + .5) * math.floor(4.5 + .5), "trunc", int(2.5) * int(4.5))
# worst relative error grids, i in 1..255, r in 1..510
i = np.arange(1, 256, dtype=np.int64)[:, None]; r = np.arange(1, 511, dtype=np.int64)[None, :]
# truncation: true (x,y) in [i,i+1)x[r,r+1); worst rel err sup = ((i+1)(r+1)-ir)/((i+1)(r+1))
tr_num, tr_den = (i + 1) * (r + 1) - i * r, (i + 1) * (r + 1)
print("trunc <=1%", int((100 * tr_num <= tr_den).sum()), "strict <1%", int((100 * tr_num < tr_den).sum()), "of", tr_num.size, "sup max", int(tr_num.max()))
# half-up: true in [i-1/2,i+1/2)x[r-1/2,r+1/2); est = ir
hi, lo = (2 * i + 1) * (2 * r + 1), (2 * i - 1) * (2 * r - 1)
under = 100 * (hi - 4 * i * r) <= hi        # (true-est)/true at upper corner
over = 100 * (4 * i * r - lo) <= lo         # (est-true)/true at lower corner
print("halfup <=1%", int((under & over).sum()))
