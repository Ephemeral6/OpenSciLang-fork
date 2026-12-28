# Independent recomputation of Boyle (1662), Defence, Part II, Ch. V tables.
# Transcribed from the TCP/EEBO text A28956 (printed pp. 60 and 64). Exact rationals.
from fractions import Fraction as F


def m(whole, num=0, den=1):
    return whole + F(num, den)


C_COND = m(29, 2, 16)  # "Added to 29 1/8 makes"
# (A, B, D as printed, E as printed)
COND = [
    (48, m(0), m(29, 2, 16), m(29, 2, 16)),
    (46, m(1, 7, 16), m(30, 9, 16), m(30, 6, 16)),
    (44, m(2, 13, 16), m(31, 15, 16), m(31, 12, 16)),
    (42, m(4, 6, 16), m(33, 8, 16), m(33, 1, 7)),
    (40, m(6, 3, 16), m(35, 5, 16), m(35)),
    (38, m(7, 14, 16), m(37), m(36, 15, 19)),
    (36, m(10, 2, 16), m(39, 4, 16), m(38, 7, 8)),
    (34, m(12, 8, 16), m(41, 10, 16), m(41, 2, 17)),
    (32, m(15, 1, 16), m(44, 3, 16), m(43, 11, 16)),
    (30, m(17, 15, 16), m(47, 1, 16), m(46, 3, 5)),
    (28, m(21, 2, 16), m(50, 5, 16), m(50)),
    (26, m(25, 3, 16), m(54, 5, 16), m(53, 10, 13)),
    (24, m(29, 11, 16), m(58, 13, 16), m(58, 2, 8)),
    (23, m(32, 3, 16), m(61, 5, 16), m(60, 18, 23)),
    (22, m(34, 15, 16), m(64, 1, 16), m(63, 6, 11)),
    (21, m(37, 15, 16), m(67, 1, 16), m(66, 4, 7)),
    (20, m(41, 9, 16), m(70, 11, 16), m(70)),
    (19, m(45), m(74, 2, 16), m(73, 11, 19)),
    (18, m(48, 12, 16), m(77, 14, 16), m(77, 2, 3)),
    (17, m(53, 11, 16), m(82, 12, 16), m(82, 4, 17)),
    (16, m(58, 2, 16), m(87, 14, 16), m(87, 3, 8)),
    (15, m(63, 15, 16), m(93, 2, 16), m(93, 1, 5)),
    (14, m(71, 5, 16), m(100, 7, 16), m(99, 6, 7)),
    (13, m(78, 11, 16), m(107, 12, 16), m(107, 7, 13)),
    (12, m(88, 7, 16), m(117, 9, 16), m(116, 4, 8)),
]

print("Condensation table, 25 rows; K = A*D of first row =", COND[0][0] * COND[0][2])
K = COND[0][0] * COND[0][2]
dev_all, dev_ok, bad = [], [], []
for A, B, D, E in COND:
    dev = (A * D / K - 1) * 100
    consistent = (B + C_COND == D)
    e_theory = K / A
    dev_all.append((dev, A))
    if consistent:
        dev_ok.append((dev, A))
    else:
        bad.append(A)
    print(f"A={A:2d} B+C={float(B + C_COND):8.4f} D={float(D):8.4f} "
          f"{'ok ' if consistent else 'BAD'} A*D={float(A * D):9.4f} dev%={float(dev):+.5f} "
          f"E_print={float(E):8.4f} 1398/A={float(e_theory):8.4f} dE={float(E - e_theory):+.4f}")
print("inconsistent rows (D != B + 29 2/16):", bad)
print("all 25: min %+.5f%% (A=%d), max %+.5f%% (A=%d)" % (
    float(min(dev_all)[0]), min(dev_all)[1], float(max(dev_all)[0]), max(dev_all)[1]))
print("consistent %d: min %+.5f%% (A=%d), max %+.5f%% (A=%d)" % (
    len(dev_ok), float(min(dev_ok)[0]), min(dev_ok)[1], float(max(dev_ok)[0]), max(dev_ok)[1]))
# control: A*(B+C) using recomputed D for the inconsistent rows
alt = [((A * (B + C_COND) / K - 1) * 100, A) for A, B, D, E in COND]
print("control, D recomputed as B+C for all 25: min %+.5f%% (A=%d), max %+.5f%% (A=%d)" % (
    float(min(alt)[0]), min(alt)[1], float(max(alt)[0]), max(alt)[1]))

print()
P0 = m(29, 3, 4)  # "Subttracted from 29 3/4 leaves"
# (A, B, D as printed); rows A=16 (E illegible) and A=20 (B illegible) noted
RARE = [
    (F(1), m(0), m(29, 3, 4)), (F(3, 2), m(10, 5, 8), m(19, 1, 8)), (F(2), m(15, 3, 8), m(14, 3, 8)),
    (F(3), m(20, 2, 8), m(9, 4, 8)), (F(4), m(22, 5, 8), m(7, 1, 8)), (F(5), m(24, 1, 8), m(5, 5, 8)),
    (F(6), m(24, 7, 8), m(4, 7, 8)), (F(7), m(25, 4, 8), m(4, 2, 8)), (F(8), m(26), m(3, 6, 8)),
    (F(9), m(26, 3, 8), m(3, 1, 8)), (F(10), m(26, 6, 8), m(3)), (F(12), m(27, 1, 8), m(2, 5, 8)),
    (F(14), m(27, 4, 8), m(2, 2, 8)), (F(16), m(27, 6, 8), m(2)), (F(18), m(27, 7, 8), m(1, 7, 8)),
    (F(20), None, m(1, 6, 8)), (F(24), m(28, 2, 8), m(1, 4, 8)), (F(28), m(28, 3, 8), m(1, 3, 8)),
    (F(32), m(28, 4, 8), m(1, 2, 8)),
]
print("Rarefaction table; residual r = D - 29.75/A (inches Hg); half division = 1/16")
for A, B, D in RARE:
    chk = "B?" if B is None else ("ok " if P0 - B == D else "BAD")
    r = D - P0 / A
    print(f"A={float(A):5.2f} D={float(D):7.4f} {chk} 29.75/A={float(P0 / A):7.4f} r={float(r):+.4f} "
          f"{'>1/16' if abs(r) > F(1, 16) else ''}".rstrip())


# --- secondary quantities (added after the blind pass, own code; numpy polyfit for slopes)
import numpy as np


def stats(label, rows):
    a = np.array([float(r[0]) for r in rows]); d = np.array([float(r[1]) for r in rows])
    ad = a * d
    slope = np.polyfit(np.log(a), np.log(d), 1)[0]
    print(f"{label}: n={len(rows)} mean(A*D)={ad.mean():.4f} pstdev/mean={ad.std() / ad.mean() * 100:.5f}% slope={slope:.6f}")


stats("cond 25", [(A, D) for A, B, D, E in COND])
stats("cond 20", [(A, D) for A, B, D, E in COND if B + C_COND == D])
stats("rare 19", [(A, D) for A, B, D in RARE])
stats("rare 18 (no A=9)", [(A, D) for A, B, D in RARE if A != 9])
stats("rare 17 (no A=9,20)", [(A, D) for A, B, D in RARE if A not in (9, 20)])
print("E exact A=42:", K / 42, "= 33 2/7 ?", K / 42 == m(33, 2, 7))
h = F(1, 16)
A, B, D = RARE[-1]
gap = (D - 2 * h) - (P0 + h) * (1 + h) / (A - h)
print("A=32 worst-case gap with +-1/16 on A0, A, B, C:", gap, float(gap))
print("A=2 with 1+1/16 in of air at 29.75:", float(P0 * F(17, 16) / 2), "vs E", float(P0 / 2), "vs D", float(RARE[2][2]))
