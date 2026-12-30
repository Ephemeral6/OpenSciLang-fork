"""Symbolic stress tests for cancellation, repeated roots and duplication."""
from math import factorial, comb
from fractions import Fraction as Q
from pathlib import Path
import sys
from sympy import Poly, symbols, ZZ
from orders import write, v

x=symbols("x")


def poly(z):
    return Poly(z,x,domain=ZZ)


def valuation(a):
    return min(v(int(t)) for t in a.all_coeffs() if t)


def pieces(t,odd):
    # Construct the numerator and denominator before any cancellation.
    p=poly(2*x+odd)*(-2)**t
    d=poly(2*x+odd-t)*factorial(t)
    for i in range(t):
        p=p*poly(x-i)*poly(x+odd-1-i)
        d=d*poly(4*x+2*odd-1-2*i)
    h=p.gcd(d)
    p=p.exquo(h)
    d=d.exquo(h)
    assert d.eval(0)%2
    assert all(coef%2==0 for coef in d.all_coeffs()[:-1])
    if odd:
        expected=Q(4**(t+1),2*(t+1)**2*comb(2*t+2,t+1))
        assert Q(int(p.eval(-1)),int(d.eval(-1)))==expected
        u=(p*d.eval(-1)-d*p.eval(-1)).exquo(poly(x+1))
        den=d*d.eval(-1)
    else:
        u=p
        den=d
    assert den.eval(0)%2
    val=valuation(u)
    if val==0:
        assert t==1 and odd
        assert valuation(u-den*poly(1+2*x))>=2
    else:
        if not odd and t==1:
            assert val>=2
        if t==2 or (t==3 and odd):
            shape=(x**2*(x+1) if t==2 else x**4) if odd else x**3*(x+1)
            assert valuation(u-2*den*poly(shape))>=2
        if t>=4 or (t==3 and not odd):
            rem=u.rem(poly(x**2*(x+1)**2))
            assert not rem or valuation(rem)>=2
    return dict(column="EO"[odd],t=t,reduced_order=val,
                numerator_degree=u.degree(),denominator_degree=den.degree())


def composition(n):
    a=[Q(0)]+[Q(4**i,2*i*i*comb(2*i,i)) for i in range(1,n+1)]
    # Coefficients of P_n(4x(1-x))-4P_n(x), without series division.
    c=[Q(0)]*(2*n+1)
    for i in range(1,n+1):
        c[i]-=4*a[i]
        for j in range(i+1):
            c[i+j]+=a[i]*4**i*(-1)**j*comb(i,j)
    assert not any(c[:n+1])
    assert sum(c)==-4*sum(a)
    assert all(z.denominator%2 and z.numerator%(1<<(n+1))==0 for z in c[n+1:])
    return dict(terms=n,first_nonzero=next(i for i,t in enumerate(c) if t),
                min_high_order=min(v(z.numerator) for z in c if z))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    dest=Path(sys.argv[1])
    rows=[pieces(t,i) for i in [0,1] for t in range(1,65)]
    write(dest,"rational",rows)
    write(dest,"duplication",[composition(n) for n in [*range(1,65),128,256]])
    print(len(rows),"rational identities and 66 polynomial compositions")
