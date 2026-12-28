# Independent recomputation of Sensors 2022, 22(9), 3425, Section 3 and Table 3.
# Inputs are the printed values (micro-strain, mV/V, V); exact rational arithmetic.
from fractions import Fraction as F

T3 = {  # Path01, Path02 (backing surface), Path03, Path04 (adhesive surface)
    "M3": ("11.6", "11.4", "-10.6", "-10.4"),
    "L4": ("50.1", "49.4", "30.5", "29.8"),
}
PRINTED_TOTAL = {"M3": F("44.00"), "L4": F("39.20")}
SENS = {"M3": F("0.101"), "L4": F("0.0856")}       # mV/V, Table 3
VOLT = {"M3": F("0.000303"), "L4": F("0.000257")}  # V, Section 3 text
VIN = F(3)                                         # V, "3 V regulated power supply"


def total(p):
    b1, b2, a1, a2 = map(F, p)
    return (b1 + b2) - (a1 + a2)


def pct(r):
    return float(100 * (r - 1))


for m, p in T3.items():
    t = total(p)
    s_abs = sum(abs(F(x)) for x in p)
    print(m, "total =", float(t), "printed", float(PRINTED_TOTAL[m]),
          "match", t == PRINTED_TOTAL[m], "| sum|eps| =", float(s_abs),
          "| V/Vin (mV/V) =", float(VOLT[m] / VIN * 1000),
          "| K=4S/total =", round(float(4 * SENS[m] * F(1, 1000) / (t * F(1, 10**6))), 3),
          "| K from V =", round(float(4 * VOLT[m] / VIN / (t * F(1, 10**6))), 3))

print("FE total-strain change %:", round(pct(total(T3["M3"]) / total(T3["L4"])), 3))
print("Table 3 sensitivity change %:", round(pct(SENS["M3"] / SENS["L4"]), 3))
print("text voltage ratio:", round(float(VOLT["M3"] / VOLT["L4"]), 4),
      "change %:", round(pct(VOLT["M3"] / VOLT["L4"]), 3))

# Counterexample: same absolute values on every path, only the adhesive-side signs flipped.
for m, p in T3.items():
    q = (p[0], p[1], str(-F(p[2])), str(-F(p[3])))
    assert [abs(F(x)) for x in p] == [abs(F(x)) for x in q]
    print(m, "adhesive signs flipped: total", float(total(p)), "->", float(total(q)))

# Synthetic pair and common-mode offsets.
syn = lambda b, a: total((b[0], b[1], a[0], a[1]))
print("synthetic b=(10,10): a=(-5,-5) ->", syn((10, 10), (-5, -5)), "; a=(5,5) ->", syn((10, 10), (5, 5)))
for c in (-20, 0, 20):
    print("common mode c =", c, ":", syn((10 + c, 10 + c), (-5 + c, -5 + c)), "; all-c:", syn((c, c), (c, c)))
