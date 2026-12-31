"""Exact upper certificate and free-S1 equality example. Python 3.8+, offline."""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb


def coefficients(bounds):
    """Yield (tail, total) scaled by the same product of exponent factorials."""
    # Each sorted sequence names one monomial in the six E odds gaps.
    for levels in combinations_with_replacement(range(1, 7), 11):
        counts = [1] + [0] * 6
        for j, a in enumerate(levels):
            b = bounds[a - 1]
            if a + b <= j:
                break  # not enough distinct labels in this prefix
            nxt = [0] * 7
            for i, ways in enumerate(counts):
                if ways:
                    # All j earlier labels lie in this nested set.
                    if i < a:
                        nxt[i + 1] += ways * (a - i)
                    nxt[i] += ways * (b - (j - i))
            counts = nxt
        else:
            yield sum(counts[5:]), sum(counts)


def witness():
    # Free S1 assignment. Pairs are (successes, attempts).
    e = list(zip((4, 7, 2, 2, 2, 5), (7, 8, 8, 9, 11, 12)))
    b = list(zip([2]*5 + [3]*6 + [5]*2 + [4]*3,
                 [3] + [4]*5 + [5]*2 + [6] + [7]*4 + [8, 9, 9]))
    assert len(e) == 6 and len(b) == 16 and all(k <= n for k, n in e + b)

    def certain(rows):
        return sum((k >= 4 and 7*k >= 4*n) or (k >= 5 and 12*k >= 5*n)
                   for k, n in rows)

    x, y = certain(e), certain(b)
    assert (x, y) == (3, 2)
    # Other probabilities are 1/2, so the remaining hits are uniform.
    left = 11 - x - y
    return Fraction(sum(comb(6-x, i) * comb(16-y, left-i)
                        for i in range(5-x, 6-x+1)), comb(22-x-y, left))


if __name__ == "__main__":
    target = witness()
    assert target == Fraction(37, 136)
    for name, bounds in [('long', (0, 0, 2, 13, 14, 16)),
                         ('short', (0, 1, 5, 13, 14, 14))]:
        ratios = [Fraction(n, d) for n, d in coefficients(bounds)]
        assert max(ratios) <= target
        print(name, len(ratios), 'nonzero denominator coefficients, max', max(ratios))
    print('free S1 attained', target)
