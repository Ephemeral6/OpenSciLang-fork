"""A factored analytic solenoidal extension on a unit-radius cylinder.

Fourier convention exp(i*(m*theta + k*z)), m nonnegative. All local
coefficients for real traces are rational if k and the radii are rational.
Complex data can be handled by separate calls for real and imaginary parts.
"""
from fractions import Fraction as F
from itertools import product


def slope(nodes,i,m):
    # Derivative at a of (r/a)^m times the cardinal polynomial.
    a=nodes[i]
    return F(m,a)+2*a*(4/(a*a-1)+sum(3/(a*a-b*b)
                                        for j,b in enumerate(nodes) if j!=i))


def local(a,m,k,trace,h):
    """Return P_real,P_imag,Q_real,Q_imag as coefficients in t=r^2-a^2.
    Multiply every part by the same factored cardinal function.
    """
    A,B,C=map(F,trace)
    if m==k==0 and A:
        raise ValueError("zero Fourier mode cannot have radial velocity")
    # P(a)=-i a A/m for m>0; P'(a)=-B.
    p=-a*A/m if m else F(0)
    # Q(a)=0. For m=0, k nonzero use Q'(a)=-i A/k.
    v=-A/k if m==0 and k else F(0)
    pre=(0,-B/(2*a),0)
    pim=(p,-h*p/(2*a),0)
    qre=(0,0,-C/(8*a*a))
    t=v/(2*a)
    qim=(0,t,(-v/a-4*a*h*t-2*t)/(8*a*a))
    return pre,pim,qre,qim


def back(a,m,k,h,blocks):
    """Recover all velocity components directly from the product rule."""
    pre,pim,qre,qim=blocks
    def first(p):
        return h*p[0]+2*a*p[1]
    def second(q):
        assert q[0]==0
        return (4*a*h+2)*q[1]+8*a*a*q[2]
    return ((-m*pim[0]/a-k*first(qim),m*pre[0]/a+k*first(qre)),
            (-first(pre)-k*m*qre[0]/a,-first(pim)-k*m*qim[0]/a),
            (-second(qre)-first(qre)/a,-second(qim)-first(qim)/a))


def extend(nodes,m,k,values):
    """Produce all local coefficients. The nodes and mode complete the encoding."""
    radii=tuple(map(F,nodes))
    assert len(radii)==len(values) and len(set(radii))==len(radii)
    assert all(0<x<1 for x in radii) and m>=0 and int(m)==m
    return [local(a,m,F(k),trace,slope(radii,j,m))
            for j,(a,trace) in enumerate(zip(radii,values))]


def symbolic(nodes,m,k,values):
    """Expand small examples in SymPy and differentiate actual polynomials."""
    import sympy as sp
    r=sp.symbols("r",positive=True)
    P=Q=sp.Integer(0)
    block=extend(nodes,m,k,values)
    rr=list(map(sp.Rational,nodes))
    k=sp.Rational(k)
    for j,(a,parts) in enumerate(zip(rr,block)):
        base=(r/a)**m*((r**2-1)/(a**2-1))**4
        for q,b in enumerate(rr):
            if q!=j:
                base*=((r**2-b**2)/(a**2-b**2))**3
        def term(row):
            return sum(sp.Rational(t)*(r**2-a**2)**l for l,t in enumerate(row))
        P+=base*(term(parts[0])+sp.I*term(parts[1]))
        Q+=base*(term(parts[2])+sp.I*term(parts[3]))
    P,Q=map(sp.expand,(P,Q))
    d=lambda x:sp.diff(x,r)
    A=sp.expand(sp.I*m*P/r+sp.I*k*d(Q))
    B=sp.expand(-d(P)-k*m*Q/r)
    C=sp.expand(-d(d(Q))-d(Q)/r+m*m*Q/r**2)
    assert sp.expand(d(r*A)+sp.I*m*B+sp.I*k*r*C)==0
    for a,target in zip(rr,values):
        for x,t in zip((A,B,C),target):
            assert sp.expand(x.subs(r,a)-sp.Rational(t))==0
    assert all(x.subs(r,1)==d(x).subs(r,1)==0 for x in (A,B,C))
    # Cartesian components use radial functions A +/- i B shifted by +/- 1.
    for x,order in ((A+sp.I*B,m+1),(A-sp.I*B,abs(m-1)),(C,m)):
        exponents=sp.Poly(sp.expand(x),r).terms()
        assert all((t[0]>=order and (t[0]-order)%2==0)
                   for t,coef in exponents if coef)
    if m==0:
        assert sp.integrate(sp.expand(r*C),(r,0,1))==0
    return A,B,C


def tests():
    radii=[F(1,4),F(2,3)]
    for m,k in product((0,1,2,5),(0,F(1,5),F(-3,5))):
        data=[(3,-2,5),(-1,4,7)]
        if m==k==0:
            data=[(0,b,c) for _,b,c in data]
        symbolic(radii,m,k,data)
    try:
        extend(radii,0,0,[(1,0,0),(0,0,0)])
    except ValueError:
        pass
    else:
        raise AssertionError("nonzero radial corner accepted")
    print("12 polynomial fields and the forbidden radial mode checked")


if __name__=="__main__":
    tests()
