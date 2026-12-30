"""Exact coefficients of the two high-index strips. Pairs represent x + y*pi**2."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial

ZERO = (F(0), F(0))


def add(*pairs):
    return tuple(map(sum, zip(*pairs)))


def scale(s, p):
    return (s*p[0], s*p[1])


def d(n):
    return F(comb(2*n, n), 4**n)


def a(n):
    return 1/(4*n*n*d(n))


def odd_factor(n):
    return F(factorial(2*n), 4**n * factorial(n))


@lru_cache(None)
def poles(k, last):
    """Sums of a(n)/(n-j) and a(n)/(n-j)^2 for n >= k > last >= 1."""
    assert k > last >= 1
    terms = [(n, a(n)) for n in range(1, k)]
    total = (-sum(t for n, t in terms), F(1, 8))
    u = {
        -1: (-F(1, 4)-sum(t/(n+1) for n, t in terms), F(1, 16)),
        1: (F(3, 2)-sum(t/(n-1) for n, t in terms if n >= 2), -F(1, 8))
    }
    z = {1: add((2*a(k-1), F(0)), scale(-3, u[1]))}
    for j in range(2, last+1):
        c = F(1, j-1)
        r = 1+(3*c+c*c)/2
        deriv = -(3*c*c+2*c**3)/2
        # Shift the lower index in the previous sums and split into poles.
        u[j] = scale(1/r, add(u[j-1], (a(k-1)/(k-j), F(0)),
                              scale(r-1, u[1]), scale(c/2, z[1])))
        z[j] = scale(1/r, add(z[j-1], (a(k-1)/(k-j)**2, F(0)),
                              scale(-deriv, u[j]), scale(deriv, u[1]),
                              scale(-c*c/2, z[1])))
    return total, u, z


@lru_cache(None)
def gram(k, x, y, side):
    """Sum a(n)*mu(n,x)*mu(n,y)/(2*(n+1))**side over n >= k."""
    assert 0 <= x < k and 0 <= y < k and side in (0, 1)
    if x > y:
        return gram(k, y, x, side)
    total, u, z = poles(k, k-1)
    if x == y == side == 0:
        return total
    # P_x(T) P_y(T) (T+1)^side has simple or double zeros.
    ans = ZERO
    if side:
        at_minus_one = F((-1)**(x+y), factorial(x+1)*factorial(y+1))
        ans = scale(at_minus_one, u[-1])
    for j in range(1, y+1):
        # Leading Laurent coefficient after removing the pole at j.
        denom = (j+1)**side
        for i in range(1, y+1):
            if i != j:
                denom *= (j-i)**(1+int(i <= x))
        if j > x:
            term = u[j]
        else:
            logderiv = F(side, j+1) + sum(
                F(1+int(i <= x), j-i) for i in range(1, y+1) if i != j)
            term = add(z[j], scale(-logderiv, u[j]))
        ans = add(ans, scale(F(1, denom), term))
    return scale(odd_factor(x)*odd_factor(y)/(2**side), ans)
