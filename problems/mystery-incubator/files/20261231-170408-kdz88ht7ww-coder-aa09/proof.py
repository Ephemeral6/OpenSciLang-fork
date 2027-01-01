"""Guerra et al. (2014), Fig. 5. Run with Python 3, standard library only.

A, B, C are rounded magnetic bearings from 5a left, 5b left, 5b right.
The error radius includes rounding. Each B belongs to one completer.
"""
from itertools import permutations, product

A = (134, 137, 155, 173, 214, 236, 268)
B = (158, 163, 175, 189, 232)
C = (12, 296, 313, 323, 351)


def distance(x, y):
    return abs((x - y + 180) % 360 - 180)


def minimum(a, b, c, e):
    """Exact continuous minimum, using the same middle bearing twice."""
    # For fixed x move C closer and A farther, respecting circular limits.
    # Distances and clips are piecewise linear with integer breakpoints.
    return min(max(0, distance(x, c) - e) - min(180, distance(x, a) + e)
               for x in range(b - e, b + e + 1))


def verify(e, expected):
    low = {t: minimum(*t, e) for t in product(A, B, C)}
    # Cover all small gains by dots that can each occur at most once.
    for (a, b, c), gain in low.items():
        if b != 232 and (gain <= 0 or (gain <= 30 and a != 268
                                      and not (e == 6 and b == 189))):
            raise ArithmeticError((a, b, c, gain))

    # Fix B order. Disjoint triples can attain all five minima together.
    best = [6, 6]
    count = 0
    for first, last in product(permutations(A, 5), permutations(C)):
        gains = [low[t] for t in zip(first, B, last)]
        for i, threshold in enumerate((0, 30)):
            best[i] = min(best[i], sum(g > threshold for g in gains))
        count += 1
    if count != 302400 or best != expected:
        raise ArithmeticError((count, best))
    print(f"e={e}, assignments={count}, min #>0={best[0]}, min #>30={best[1]}")


if __name__ == "__main__":
    verify(5, [4, 3])
    verify(6, [4, 2])
