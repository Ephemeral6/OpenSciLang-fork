"""Exact stress checks for the accounting arguments. Run python3 -I -B -S account.py.
Angles in units of pi, in Q(sqrt(2)); coefficient vectors keep source tables
separate even if the same angle occurs across tables. No submission imports.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from collections import defaultdict, Counter
from fractions import Fraction as Q
from math import isqrt

if not __debug__:
    raise RuntimeError("assertions required")


class A:
    def __init__(self, a, b=0):
        self.x, self.y = Q(a), Q(b)

    def __eq__(self, w):
        w = el(w)
        return (self.x, self.y) == (w.x, w.y)

    def __hash__(self):
        return hash((self.x, self.y)) if self.y else hash(self.x)

    def __add__(self, w):
        w = el(w)
        return A(self.x + w.x, self.y + w.y)

    __radd__ = __add__

    def __neg__(self):
        return A(-self.x, -self.y)

    def __sub__(self, w):
        return self + (-el(w))

    def __rsub__(self, w):
        return el(w) + (-self)

    def __mul__(self, w):
        return A(self.x * w, self.y * w)

    __rmul__ = __mul__

    def floor(self):
        # floor of a+b sqrt(2) by integer square root, with sign correction
        den = self.x.denominator * self.y.denominator
        x, y = int(den * self.x), int(den * self.y)
        r = isqrt(2 * y * y)
        return (x + (r if y >= 0 else -r - 1)) // den

    def __lt__(self, w):
        return (self - w).floor() < 0

    def __gt__(self, w):
        return (el(w) - self).floor() < 0


def el(w):
    return w if isinstance(w, A) else A(w)


R = A(Q(1, 2))


def check(p):
    k = 2**p
    d = k // 4
    delta = A(Q(1, k))
    stock = defaultdict(Counter)

    def add(a, i, u):
        assert a > 0 and a < 1
        stock[a][i] += u

    def row(i, L, multi, base=False):
        assert L > 0
        total = sum(a * n for a, n in multi)
        number = sum(n for a, n in multi)
        assert number >= 3 and total == (number - 2 if base else 2)
        for a, n in multi:
            add(a, i, (n if base else -n) * L)

    # Main cases: repeated beta=gamma, mixed irrational swaps crossing
    # group boundaries, and a short last group. beta_1+beta_2=delta.
    u = A(Q(1, 2 * k), Q(1, 8 * k))
    I = [delta * Q(1, 2)] * (4 * k)
    II = [u] * (2 * k) + [delta - u] * (2 * k)
    III = II[1:] + [u * Q(1, 3), u * Q(2, 3)]
    IV = [A(Q(2, 2 * k + 1))] * (2 * k + 1)
    cases = (I, II, III, IV)
    need = []
    pairs = 0
    count = 0
    rights = []
    for i, betas in enumerate(cases):
        assert sum(betas) == 2 and all(b > 0 and b < delta for b in betas)
        g = (len(betas) + d - 1) // d
        # closed form z_j is the remainder of the prefix sum of betas
        prefix = A(0)
        L = 0
        for j in range(g):
            angles = betas[j * d : j * d + d]
            z = prefix - delta * (prefix * k).floor()
            old = (prefix * k).floor()
            prefix += sum(angles)
            new = (prefix * k).floor()
            z1 = prefix - delta * new
            t, u0 = R + z, R + delta * len(angles) - sum(angles) - z
            t1 = R + z1
            supplies = [(1 - delta + b, 1) for b in angles] + [(R, 2), (t, 1), (u0, 1)]
            row(i, 1, supplies, True)
            for b in angles:
                add(1 - b, i, 1)
                row(i, 1, [(1 - b, 1), (1 - delta + b, 1), (delta, 1)])
                pairs += int(1 - b == 1 - delta + b)
            # floor differences avoid modular recurrence in the manuscript
            m = k - len(angles) + new - old
            assert m > 0
            row(i, 1, [(u0, 1), (t1, 1), (delta, m)])
            L += m + len(angles)
            count += 1
        assert z1 == 0 and L == k * (g + 2)
        need.append(L)
        rights.append(2 * g)
    # One common chain. Vector of lengths, one formal basis element per table.
    for j in range(p - 1):
        e = delta * 2**j
        for i, L in enumerate(need):
            length = Q(L, 2**j)
            if j == p - 2:
                assert e == Q(1, 4)
                height = length / 2
                row(i, height, [(e, 2), (R, 1)], True)
            else:
                height = length
                row(i, height, [(e, 1), (R - e, 1), (R, 1)], True)
                row(i, length / 4, [(R - e, 4), (e * 2, 2)])
            rights[i] += height
        count += 1
    # All vertical right angles are independently counted. Horizontal circles
    # add only R and take one quarter of their combined length in a 4R row.
    for i, T in enumerate(rights):
        assert stock[R][i] == T
        row(i, Q(T, 4), [(R, 4)])
    assert all(not any(v.values()) for v in stock.values())
    assert pairs >= 4 * k
    print(
        "p",
        p,
        "delta=1/" + str(k),
        "prisms",
        count,
        "same-angle pairs",
        pairs,
        "H coefficients",
        need,
        "remaining entries 0",
    )
    # A deliberately doubled final height leaves a surplus L of angle 1/4.
    for i, L in enumerate(need):
        add(A(Q(1, 4)), i, Q(L, 2 ** (p - 2)))
    assert all(stock[A(Q(1, 4))][i] > 0 for i in range(len(cases)))


def finite():
    # Pure X and upper endpoint m=3l generate the full closed feasible wedge.
    labels = "ABFCDEUVR"
    for x, y in [(1, 0), (1, 3), (40, 9), (1, 4)]:
        H, J = 40 * x + Q(80 * y, 3), Q(2 * y, 3)
        L = Counter(A=120 * x, B=60 * x, F=60 * y, C=H, D=H, E=H, U=30 * J, V=60 * J)
        for a, b in [
            ("AAC", H - 30 * J),
            ("ABD", H - 60 * J),
            ("BEE", H / 2),
            ("FCU", 30 * J),
            ("FDV", 60 * J),
        ]:
            for c in a:
                L[c] -= b
        assert not any(L[c] for c in labels)
        assert (H - 60 * J >= 0) == (y <= 3 * x)
        print("finite l,m", x, y, "H,J", H, J, "ABD", H - 60 * J)


if __name__ == "__main__":
    finite()
    for p in range(2, 8):
        check(p)
    print("PASS, including irrational input, true collisions, and negative control")
