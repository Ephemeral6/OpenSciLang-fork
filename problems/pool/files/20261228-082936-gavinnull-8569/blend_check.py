"""Independent check of the two-host blended-transit counterexample.

Model: single band, constant background, everything normalized to the
out-of-transit total flux.  Star shares wA, wB, background wG (sum 1).
If host h dims by its own fractional depth d_h * s(t), the total flux is
1 - w_h * d_h * s(t).  Matching an observed total curve 1 - D s(t) forces
d_h = D / w_h, which is physical only when 0 <= d_h <= 1.
"""
from fractions import Fraction as F
import random

wA, wB, wG = F(3, 5), F(3, 10), F(1, 10)
assert wA + wB + wG == 1
D = F(3, 50)


def total(w_host, d_host, s):
    return [1 - w_host * d_host * q for q in s]


def channels(host, d, s):
    # each star normalized to its own out-of-transit flux
    a = [1 - d * q if host == "A" else F(1) for q in s]
    b = [1 - d * q if host == "B" else F(1) for q in s]
    return a, b


dA, dB = D / wA, D / wB
print("intrinsic depths: d_A =", dA, " d_B =", dB)

# 1) exact equality of total curves on many random rational templates
rng = random.Random(1)
for trial in range(200):
    s = [F(rng.randint(0, 1000), 1000) for _ in range(rng.randint(3, 60))]
    tA, tB = total(wA, dA, s), total(wB, dB, s)
    assert tA == tB == [1 - D * q for q in s]
    cA, cB = channels("A", dA, s), channels("B", dB, s)
    if max(s) > 0:
        assert cA != cB
print("200 random templates: total curves identical, resolved channels differ")

# 2) the 5-point template and resolved channels at mid-transit
s5 = [F(0), F(1, 2), F(1), F(1, 2), F(0)]
print("H_A channels at s=1:", [c[2] for c in channels("A", dA, s5)])
print("H_B channels at s=1:", [c[2] for c in channels("B", dB, s5)])
print("max resolved-channel difference:",
      max(abs(x - y) for x, y in zip(channels("A", dA, s5)[0], channels("B", dB, s5)[0])),
      max(abs(x - y) for x, y in zip(channels("A", dA, s5)[1], channels("B", dB, s5)[1])))

# 3) feasibility domain: d_h = D / w_h must lie in [0, 1]
for Dt in [F(0), F(3, 50), F(3, 10), F(31, 100), F(2, 5), F(3, 5), F(61, 100)]:
    okA, okB = Dt / wA <= 1, Dt / wB <= 1
    print(f"D={str(Dt):>7}: A feasible={okA} (d_A={Dt / wA}), B feasible={okB} (d_B={Dt / wB})")

# 4) negative control (outside the record's domain): hosts with different
# template shapes.  Example: B's own event is a box, A's a V-shape with the same
# peak loss; total curves then differ.
sV = [F(0), F(1, 2), F(1), F(1, 2), F(0)]
sBox = [F(0), F(1), F(1), F(1), F(0)]
diff = [x - y for x, y in zip(total(wA, dA, sV), total(wB, dB, sBox))]
print("negative control (different shapes): total-curve differences =", diff)

# 5) Howell et al. 2019 Table 4 depths (mag) -> fractional flux loss
for label, dm in [("832 nm aperture", 0.0126), ("832 nm speckle", 0.018), ("562 nm aperture", 0.0231)]:
    print(f"{label}: {dm} mag -> 1-10^(-dm/2.5) = {1 - 10 ** (-dm / 2.5):.5f}")
