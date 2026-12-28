"""Supplementary checks after reading the record (C1 first triple, C2 count, C3 cases, C4 constant-drop)."""
from fractions import Fraction as F
import itertools

def circuit(i, r1, r2):
    assert all(0 <= x <= 255 for x in (i, r1, r2))
    return i * (r1 + r2)

first = next(t for t in itertools.product(range(256), repeat=3)
             if circuit(*t) != circuit(t[1], t[0], t[2]))
print("C1 lexicographically first intended triple:", first, "->", circuit(*first), "V; swapped ->", circuit(first[1], first[0], first[2]), "V")

lossy = sum(1 for A in range(256) for L in range(1, 256) if (A // L) * L != A)
print("C2 lossy pairs A in 0..255, L in 1..255:", lossy, "/", 256 * 255)

def rhe(x): return round(x)                 # half-even on Fraction
def rhu(x): return int(F(x) + F(1, 2)) if x >= 0 else None  # half-up for x>=0 (floor(x+1/2))
i, r1, r2 = F(1), F(1, 2), F(1, 2)
print("C3 exact:", i * (r1 + r2), "| each half-even:", circuit(rhe(i), rhe(r1), rhe(r2)),
      "| each half-up:", circuit(rhu(i), rhu(r1), rhu(r2)), "| sum then round:", rhe(i) * rhe(r1 + r2))
print("C3 current: exact", F(1, 2) * 2, "| round(1/2) half-even ->", circuit(rhe(F(1, 2)), 1, 1))

R = F(7, 10) / 1
print("C4 constant 0.7 V: R =", R, "; ohmic at 2 A:", R * 2, "; at 3 A:", R * 3, "; element: 7/10")
