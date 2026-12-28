# Independent check for legacy-18978483edf1: series(u8,u8)->u16 into voltage(u8,u16)->u32
import numpy as np
U16, U32 = 2**16 - 1, 2**32 - 1
r = np.arange(256, dtype=np.int64)
R = (r[:, None] + r[None, :])                      # series over all u8 x u8
print("series max", R.max(), "fits u16:", R.max() <= U16, "min", R.min())
i = np.arange(256, dtype=np.int64)
V = i[:, None, None] * R[None, :, :]               # circuit over all u8^3 (16,777,216 cases)
print("cases", V.size, "circuit max", V.max(), "= 255*510:", V.max() == 255 * 510, "fits u32:", V.max() <= U32)
print("voltage max over full u16 domain", 255 * U16, "fits u32:", 255 * U16 <= U32)
split = i[:, None, None] * r[None, :, None] + i[:, None, None] * r[None, None, :]
print("I*(R1+R2) == I*R1 + I*R2 on all u8^3:", bool((split == V).all()))
# example
I, R1, R2 = 2, 12, 18
print("example: Rs", R1 + R2, "V", I * (R1 + R2), "V1", I * R1, "V2", I * R2, "sum", I * R1 + I * R2)
# negative controls
print("neg: u8 + u8 into u8 overflows at", 255 + 255, "> 255:", 255 + 255 > 255)
print("neg: u8 * u16 into u16 would overflow:", 255 * 510 > U16)
print("neg: i*kOhm mix 2 A * 12 kOhm entered as 12 gives", 2 * 12, "V instead of", 2 * 12000)

from fractions import Fraction as F
a = np.arange(256, dtype=np.int64)
I, R1, R2 = np.meshgrid(a, a, a, indexing="ij")
V = I * (R1 + R2)
over = V > 65535
print("triples over u16:", int(over.sum()))
idx = np.argwhere(over)[0]                       # argwhere is in C (lexicographic) order
print("first over u16 (lex):", idx.tolist(), int(V[tuple(idx)]))
S = a[:, None] + a[None, :]
print("series pairs > 255:", int((S > 255).sum()), "zero-sum pairs:", np.argwhere(S == 0).tolist())
Rs = R1 + R2
pos = Rs > 0
print("inverse V//(r1+r2) != i when r1+r2>0:", int((V[pos] // Rs[pos] != I[pos]).sum()))
Vsw = R1 * (I + R2)                              # circuit(r1, i, r2)
print("swap i<->r1 differs:", int((Vsw != V).sum()), "255*65280 =", 255 * 65280)
print("circuit(2,3,4) =", 2 * (3 + 4))
print("N1 1A 2||2: series rule", 1 * (2 + 2), "true", 1 / (1 / F(2) + 1 / F(2)) * 1)
print("N1b 3A 6||3: series rule", 3 * (6 + 3), "true", 3 / (1 / F(6) + 1 / F(3)))
print("N2 circuit(12,2,18) =", 12 * (2 + 18))
print("N3 circuit(2,12,1) =", 2 * (12 + 1), "true 2*(12+1000) =", 2 * 1012)
print("N4 series(voltage(2,12),18) =", 2 * 12 + 18, "voltage(2,200) =", 400)
