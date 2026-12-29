"""Constants used in the text (mpmath interval arithmetic, 120 bits)."""
from mpmath import iv
iv.prec = 120
deg = iv.pi / 180
print("Lemma 1: 2cos(57.137 deg) in", 2 * iv.cos(iv.mpf(57137) / 1000 * deg))
print("Lemma 1: angle 180 - 2*57.137 =", 180 - 2 * iv.mpf(57137) / 1000, "deg")
for k, m in ((0, "0.92744"), (1, "0.94216"), (2, "0.96587"), (3, "0.97966")):
    mm = iv.mpf(int(m.replace("0.", ""))) / 10 ** 5
    print("k=%d certified m >= %s : 1/m - 1 <=" % (k, m), 1 / mm - 1)
