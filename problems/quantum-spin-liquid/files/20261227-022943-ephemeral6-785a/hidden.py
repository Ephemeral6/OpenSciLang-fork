"""Hidden symmetry of the 4x4 torus at g=0: label each coordinate by the Gray code
0->00, 1->01, 2->11, 3->10 (x in the low two bits, y in the high two bits); torus
nearest neighbours then differ in exactly one bit of the 4-bit word (4D hypercube).
Swapping the two middle bits is a site permutation that keeps all NN bonds."""
import numpy as np
import ed
gray = [0b00, 0b01, 0b11, 0b10]
inv = {v: k for k, v in enumerate(gray)}
code = [gray[i % 4] | (gray[i // 4] << 2) for i in range(16)]
dec = {c: i for i, c in enumerate(code)}
def swap_mid(c):
    b1, b2 = (c >> 1) & 1, (c >> 2) & 1
    return (c & 0b1001) | (b1 << 2) | (b2 << 1)
p = [dec[swap_mid(code[i])] for i in range(16)]
nn, dd = ed.bonds(True)
print("NN bonds differ in one bit:", all(bin(code[a] ^ code[b]).count("1") == 1 for a, b in nn))
img = lambda bl: {tuple(sorted((p[a], p[b]))) for a, b in bl}
print("NN set preserved:", img(nn) == set(nn))
print("diagonal bonds mapped outside the diagonal set:", len(img(dd) - set(dd)), "of", len(dd))
# is it a lattice symmetry? compare with the 128 space-group permutations
from dims import group, C4V
print("is a space-group element:", p in group(4, C4V))
st, idx = ed.basis(8)
P = ed.perm_matrix(st, idx, p)
H1 = ed.bond_matrix(st, idx, nn); H2 = ed.bond_matrix(st, idx, dd)
print("||[P,H1]|| =", abs(P @ H1 - H1 @ P).max(), " ||[P,H2]|| =", abs(P @ H2 - H2 @ P).max())
