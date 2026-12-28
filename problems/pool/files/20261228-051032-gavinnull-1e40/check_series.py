"""Independent check of the u8 series-resistance claims (legacy-f76d64e22988).

Exhaustive over all u8 pairs; uses only the standard library.
"""
from decimal import Decimal, ROUND_HALF_EVEN, ROUND_HALF_UP
from fractions import Fraction
import itertools

# C2: widened sum of two u8 values
sums = [a + b for a, b in itertools.product(range(256), repeat=2)]
print("pairs:", len(sums), "min:", min(sums), "max:", max(sums))
print("max <= 0xFFFF (u16):", max(sums) <= 0xFFFF, "| fits 9 bits:", max(sums) < 2**9)
wrap = sum(1 for s in sums if s > 255)
print("negative control, pairs that overflow a u8 result (wrap mod 256):", wrap)
print("example wrap: (255+255) mod 256 =", (255 + 255) % 256)

# C3: zero total only for (0,0) among integer pairs
zeros = [(a, b) for a, b in itertools.product(range(256), repeat=2) if a + b == 0]
print("integer pairs with total 0:", zeros)

# C1 control: series formula from same current + KVL, exact rational arithmetic
V = Fraction(12)
for r1, r2 in [(Fraction(100), Fraction(220)), (Fraction(1), Fraction(254)), (Fraction(255), Fraction(255))]:
    I = V / (r1 + r2)
    assert I * r1 + I * r2 == V  # voltage drops add to source voltage
print("KVL control (V = I r1 + I r2 with I = V/(r1+r2)) passed for 3 cases")


def q(x, mode):
    return int(Decimal(x).quantize(Decimal(1), rounding=mode))


# C3/C4: quantising real-valued inputs before summing
cases = ["0.3+0.1", "0.4+0.4", "0.5+0", "0.5+0.5", "1.5+0", "2.5+0", "0.49+0.49", "254.5+255"]
print("case | q_even(r1)+q_even(r2) | q_up(r1)+q_up(r2) | q_even(sum) | q_up(sum)")
for c in cases:
    a, b = c.split("+")
    he = q(a, ROUND_HALF_EVEN) + q(b, ROUND_HALF_EVEN)
    hu = q(a, ROUND_HALF_UP) + q(b, ROUND_HALF_UP)
    s = str(Decimal(a) + Decimal(b))
    print(c, "|", he, "|", hu, "|", q(s, ROUND_HALF_EVEN), "|", q(s, ROUND_HALF_UP))

# ties: count u8-range half-integers where the two rules differ
halves = [Decimal(k) + Decimal("0.5") for k in range(0, 255)]
diff = [h for h in halves if q(h, ROUND_HALF_EVEN) != q(h, ROUND_HALF_UP)]
print("half-integers 0.5..254.5:", len(halves), "where half-even != half-up:", len(diff),
      "(first:", diff[0], "->", q(diff[0], ROUND_HALF_EVEN), "vs", q(diff[0], ROUND_HALF_UP), ")")
print("254.5 -> half-even", q("254.5", ROUND_HALF_EVEN), "half-up", q("254.5", ROUND_HALF_UP),
      "(half-up leaves u8 range:", q("254.5", ROUND_HALF_UP) > 255, ")")
print("255.5 -> half-even", q("255.5", ROUND_HALF_EVEN), "half-up", q("255.5", ROUND_HALF_UP))

# Added after the blind pass: individual numbers stated in the record.
print("2.5+2.5 per-term half-even:", q("2.5", ROUND_HALF_EVEN) * 2, "(Python round:", round(2.5) * 2, ")")
print("0.9+0.9 per-term floor: 0, total error", Decimal("1.8") - 0)
print("u8 wrap 255+1:", (255 + 1) % 256, "| saturate:", min(255 + 1, 255))
print("i*(r1+r2) bound 255*510 =", 255 * 510, "<= 2**32-1:", 255 * 510 <= 2**32 - 1)


def par(a, b):
    return Fraction(a * b, a + b)


r = 12 + par(18, 18)
print("F1 shunt: R =", r, "V =", 2 * r, "| series rule:", 12 + 18, 2 * (12 + 18))
print("F2 two 2-ohm in parallel at 1 A: R =", par(2, 2), "V =", 1 * par(2, 2), "| series rule 4 ohm, 4 V")
agree = [(a, b, c) for a in range(16) for b in range(16) for c in range(1, 16) if a + par(b, c) == a + b]
print("triples r1,r2 in 0..15, r3 in 1..15:", 16 * 16 * 15, "agree:", len(agree),
      "all with r2==0:", all(b == 0 for _, b, _ in agree))
