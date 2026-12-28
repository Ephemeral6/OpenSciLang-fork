# Independent check of three collinear velocity-addition counterexamples.
# Einstein 1905, sec. 5: V = (v + w) / (1 + v w / c^2). Velocities below are in units of c.
# Exact arithmetic only (fractions.Fraction and Python integers).
from fractions import Fraction as F


def add(a, b):
    return (a + b) / (1 + a * b)


print("== controls ==")
print("3/5 (+) 3/5 =", add(F(3, 5), F(3, 5)), "(expected 15/17)")
print("1/3 (+) 1/3 =", add(F(1, 3), F(1, 3)), "(expected 3/5)")

print("== C1: naive sum exactly c ==")
a = b = F(1, 2)
print("naive a+b =", a + b, "; relativistic =", add(a, b))
# all reduced fractions in (0,1) with denominator <= 6, pairs with a+b == 1
fr = sorted({F(p, q) for q in range(2, 7) for p in range(1, q)}, key=lambda t: (t.denominator, t.numerator))
hits = [(x, y) for x in fr for y in fr if x + y == 1]
hits.sort(key=lambda t: (max(t[0].denominator, t[1].denominator), t[0].denominator, t[1].denominator, t[0], t[1]))
print("pairs with a+b=1, denominators<=6, first 5 by (max denom, denoms, values):", [(str(x), str(y)) for x, y in hits[:5]])
print("fractions in (0,1) with denominator 2:", [str(t) for t in fr if t.denominator == 2])

print("== C2: a=1, b=-1 ==")
a, b = F(1), F(-1)
print("numerator a+b =", a + b, "; denominator 1+ab =", 1 + a * b)
a, b = F(2), F(-1, 2)
print("a=2, b=-1/2: numerator =", a + b, "; denominator =", 1 + a * b)
print("1 (+) 1/2 =", add(F(1), F(1, 2)), "; -1 (+) 1/2 =", add(F(-1), F(1, 2)))

print("== C3: u8 fixed point, unit c/256 ==")
S = 256
N = S * S  # W = N (x+y) / (N + x y), exact result in units of c/256


def num_den(x, y):
    return N * (x + y), N + x * y


fl_max = 0
round_hits, even_hits, ties = [], [], []
for x in range(256):
    for y in range(256):
        n, d = num_den(x, y)
        assert n < S * d  # exact value < 256 (i.e. < c)
        fl = n // d
        fl_max = max(fl_max, fl)
        r = (2 * n + d) // (2 * d)  # round half up
        if 2 * (n % d) == d:
            ties.append((x, y))
        q, rem = divmod(n, d)
        re = q + (1 if 2 * rem > d or (2 * rem == d and q % 2 == 1) else 0)  # round half to even
        if r >= S:
            round_hits.append((x, y))
        if re >= S:
            even_hits.append((x, y))
print("pairs checked:", 256 * 256)
print("floor: max result =", fl_max, "(<= 255 means no overflow)")
print("exact ties (remainder exactly 1/2):", len(ties))
print("round-half-up results >= 256:", len(round_hits))
print("  lexicographically first (x,y):", min(round_hits), "; first with y<=x:", min((p for p in round_hits if p[1] <= p[0]), default=None))
print("  min x among hits:", min(p[0] for p in round_hits), "; y values:", sorted({p[1] for p in round_hits}))
print("round-half-even results >= 256:", len(even_hits), "same set:", set(even_hits) == set(round_hits))
wide = {(2 * num_den(*p)[0] + num_den(*p)[1]) // (2 * num_den(*p)[1]) for p in round_hits}
print("  distinct wide results among hits:", sorted(wide), "; values mod 256:", sorted({w % 256 for w in wide}))
ms = min(x + y for x, y in round_hits)
print("  min x+y among hits:", ms, "pairs:", [p for p in round_hits if sum(p) == ms])
print("  smallest diagonal hit x=y:", min(x for x, y in round_hits if x == y))
print("max N(x+y):", max(num_den(x, y)[0] for x in range(256) for y in range(256)),
      "; max (floor+1)*d:", max((num_den(x, y)[0] // num_den(x, y)[1] + 1) * num_den(x, y)[1] for x in range(256) for y in range(256)),
      "; 2^32 =", 2 ** 32)
print("pairs with x+y > 255 (u8 sum would wrap):", sum(1 for x in range(256) for y in range(256) if x + y > 255))
n, d = num_den(86, 254)
print("x=86,y=254: round half up =", (2 * n + d) // (2 * d))
n, d = num_den(86, 255)
print("x=86,y=255: exact value =", F(n, d), "; N(x+y) =", n, "; N+xy =", d, "; quotient =", n // d, "rem", n % d, "; frac =", F(n, d) - n // d)
print("  float value =", n / d, "; round half up =", (2 * n + d) // (2 * d), "; as u8 =", ((2 * n + d) // (2 * d)) % 256)
n, d = num_den(85, 255)
print("x=85,y=255: value =", n / d, "; round half up =", (2 * n + d) // (2 * d))
n, d = num_den(128, 128)
print("x=y=128 (c/2 each): value =", n / d, "(expected 4/5*256 = 204.8)")
