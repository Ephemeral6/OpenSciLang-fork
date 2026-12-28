"""Independent check of two-resistor parallel claims (exact rational arithmetic)."""
from fractions import Fraction as F
from math import gcd

N = 255

def par(r1, r2):
    # node analysis: same V across both branches, I = V/r1 + V/r2
    return 1 / (F(1, r1) + F(1, r2))

# C1: closed form equals node-analysis result on all pairs
assert all(par(a, b) == F(a * b, a + b) for a in range(1, N + 1) for b in range(1, N + 1))

# C2: count ordered pairs with integer parallel value (two independent methods)
pairs = [(a, b) for a in range(1, N + 1) for b in range(1, N + 1)]
cnt_frac = sum(1 for a, b in pairs if par(a, b).denominator == 1)
cnt_div = sum(1 for a, b in pairs if (a * b) % (a + b) == 0)
# third method: integer iff a=k*m*(m+n), b=k*n*(m+n) with gcd(m,n)=1
s = set()
for m in range(1, N + 1):
    for n in range(1, N + 1):
        if gcd(m, n) != 1:
            continue
        base_a, base_b = m * (m + n), n * (m + n)
        k = 1
        while k * base_a <= N and k * base_b <= N:
            s.add((k * base_a, k * base_b))
            k += 1
print("total ordered pairs:", len(pairs))
print("integer count (Fraction):", cnt_frac)
print("integer count (divisibility):", cnt_div)
print("integer count (parametrisation):", len(s))
print("diagonal r1=r2 even (r/2 integer):", sum(1 for a in range(1, N + 1) if a % 2 == 0))
print("unordered pairs incl. diagonal:", sum(1 for a, b in pairs if a <= b and (a * b) % (a + b) == 0))
# negative control: 1 and 2 ohm -> 2/3, not integer; positive control 3||6 = 2
print("control 1||2 =", par(1, 2), "; 3||6 =", par(3, 6))

# C3: 3 A into 3 || 6
I = F(3)
print("V parallel =", I * par(3, 6), "V ; V if series =", I * (3 + 6), "V")
print("branch currents 3 ohm, 6 ohm:", I * par(3, 6) / 3, I * par(3, 6) / 6)
