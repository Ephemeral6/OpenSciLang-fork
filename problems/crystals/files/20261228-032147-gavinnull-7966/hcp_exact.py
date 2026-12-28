"""Rigorous upper bound on the energy per atom of a periodic arrangement (cell + basis
in a JSON like crystal-baseline/hcp.json), V(r) = r^-12 - 2 r^-6, each pair once.

Coordinates are exact rationals scaled to integers, so |d|^2 * L^2 = M is an exact integer.
Pairs with |d| <= R are grouped by M; each group term is bracketed between exact integer
floor and ceiling at resolution 2^-200, and the upper end is rounded up to 9 decimals.
All omitted pairs have |d| > R > 2^(-1/6), hence V < 0, so the truncated sum is an
upper bound on the energy per atom.  Usage: python hcp_exact.py CELL.json R [scale]
"""
import json, sys, math
from fractions import Fraction as F
from collections import Counter

d = json.load(open(sys.argv[1]))
R = F(sys.argv[2])
scale = F(sys.argv[3]) if len(sys.argv) > 3 else F(1)
cell = [[F(x) * scale for x in v] for v in d["cell"]]
basis = [[F(x) for x in f] for f in d["atoms"]]
cart = [[sum(f[i] * cell[i][j] for i in range(3)) for j in range(3)] for f in basis]
L = 1
for v in cell + cart:
    for x in v:
        L = L * x.denominator // math.gcd(L, x.denominator)
A = [[int(x * L) for x in v] for v in cell]
P = [[int(x * L) for x in v] for v in cart]
RL2 = R * R * L * L  # compare M <= RL2

# translation ranges: |n_i| <= R * |b_i| + 1 where b_i are reciprocal vectors (float, generous)
import numpy as np
Af = np.array([[float(x) for x in v] for v in cell])
B = np.linalg.inv(Af).T
nmax = [int(math.ceil(float(R) * np.linalg.norm(B[i]))) + 2 for i in range(3)]
cnt = Counter()
for a in range(len(P)):
    for b in range(len(P)):
        base = [P[b][j] - P[a][j] for j in range(3)]
        for n1 in range(-nmax[0], nmax[0] + 1):
            v1 = [base[j] + n1 * A[0][j] for j in range(3)]
            for n2 in range(-nmax[1], nmax[1] + 1):
                v2 = [v1[j] + n2 * A[1][j] for j in range(3)]
                for n3 in range(-nmax[2], nmax[2] + 1):
                    x = v2[0] + n3 * A[2][0]
                    y = v2[1] + n3 * A[2][1]
                    z = v2[2] + n3 * A[2][2]
                    M = x * x + y * y + z * z
                    if M == 0 or M > RL2:
                        continue
                    cnt[M] += 1
L2, L6 = L * L, L ** 6
# energy per atom = (1/(2 * natoms)) * sum over ordered pairs (a, b+n) of V
# each group term c*(L^12 - 2 L^6 M^3)/M^6 is bracketed by floor/ceil at 2^-K (exact integers)
K = 200
lo = hi = 0
for M, c in cnt.items():
    q3 = M ** 3  # (|d|^2)^3 * L^6
    t_num, t_den = c * (L6 * L6 - 2 * L6 * q3) << K, q3 * q3
    fl = t_num // t_den
    lo += fl
    hi += fl if fl * t_den == t_num else fl + 1
e_lo = F(lo, (2 * len(P)) << K)
e_hi = F(hi, (2 * len(P)) << K)
e = e_hi
up = -((-e_hi * 10 ** 9).__floor__())  # ceil(e_hi*1e9)
det = (cell[0][0] * (cell[1][1] * cell[2][2] - cell[1][2] * cell[2][1])
       - cell[0][1] * (cell[1][0] * cell[2][2] - cell[1][2] * cell[2][0])
       + cell[0][2] * (cell[1][0] * cell[2][1] - cell[1][1] * cell[2][0]))
minM = min(cnt)
print(f"R={float(R)} scale={scale} L={L} nmax={nmax} ordered pairs={sum(cnt.values())} distinct M={len(cnt)}")
print(f"min distance = {math.sqrt(minM) / L:.9f}  density = {float(len(P) / abs(det)):.9f}")
q, r = divmod((-e).numerator * 10 ** 20, (-e).denominator)
print("truncated energy per atom (upper end of bracket) = -%d.%020d..." % divmod(q, 10 ** 20))
print(f"bracket width = {float(e_hi - e_lo):.2e}")
print(f"rigorous upper bound: e <= {up}e-9 = {up / 1e9:.9f}")
