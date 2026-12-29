"""Conservative shell energy bounds on IEEE-754 binary64.
The branch deciding which split to use need not be certified. Validate
the inequalities for the selected split using only elementary operations.
"""
from fractions import Fraction as F
from math import isqrt
import numpy as np

UNIT=1<<34
PI_HIGH=F(3141593,1_000_000)


def lower(x):
    # All uses expect nonnegative true answers, or lower bound their
    # positive part. One outward step includes rounding of a basic operation.
    return np.maximum(0.,np.nextafter(x,-np.inf))


def upper(x):
    return np.nextafter(x,np.inf)


def log_bounds(a,b):
    a,b=F(a),F(b)
    assert 0<a<b<=1
    t=(b-a)/(b+a)
    lo=2*(t+t**3/3+t**5/5)
    return lo,lo+2*t**7/(7*(1-t*t))


def ceil_root(x):
    # Dyadic rational upper bound for a nonnegative rational square root.
    assert x>=0
    d=1<<65
    n=isqrt(x.numerator*d*d//x.denominator)
    return F(n+int(n*n*x.denominator<x.numerator*d*d),d)


def enclosing_peak(a,b,length,residual):
    # The unconstrained maximum is monotone in each endpoint.
    A,B=ceil_root(a),ceil_root(b)
    peak=((A+B+ceil_root((A-B)**2+residual*length/2))/2)**2
    return peak,residual*length/8


def norms(x,y):
    """Lower bounds on the sum and absolute difference of square roots."""
    assert np.all(x>=0) and np.all(y>=0)
    a,b=np.sqrt(x),np.sqrt(y)
    add=lower(lower(a)+lower(b))
    diff=lower(lower(np.maximum(a,b))-upper(np.minimum(a,b)))
    return lower(add*add),lower(diff*diff)


def weights(x):
    # Even depth is a lower bound on F, odd an upper bound.
    a=upper(11+upper(x/13))
    a=lower(9+lower(x/a))
    a=upper(7+upper(x/a))
    a=lower(5+lower(x/a))
    a=upper(3+upper(x/a))
    f=lower(1+lower(x/a))
    b=upper(9+upper(x/11))
    b=lower(7+lower(x/b))
    b=upper(5+upper(x/b))
    b=lower(3+lower(x/b))
    b=upper(1+upper(x/b))
    T=lower(x/b)
    # Complementary bounds ensure sensible estimates even at the large
    # log gaps between the few innermost rings.
    return np.maximum(f,lower(np.sqrt(x))),np.maximum(T,lower(x/upper(np.sqrt(upper(1+x)))))


def rounded(values):
    v=values*UNIT
    assert np.isfinite(v).all() and v.min()>=0 and v.max()<2**48
    assert v.shape[1]<8192
    return np.floor(v).astype(np.int64).sum(axis=1)


def certify(z,w,lengths,alphas,scale):
    """Array z contains unscaled powers at increasing radii.
    Frequencies w already round downward. alphas are exact dyadics.
    """
    small=lower(np.array([float(e[0]) for e in lengths]))[:,None]
    large=upper(np.array([float(e[1]) for e in lengths]))[:,None]
    v=alphas[:,None]
    mult=lower(float(scale))
    cost=[]
    for i in range(0,len(v),32):
        ix=slice(i,i+32)
        plus,minus=norms(z[:-1][ix],z[1:][ix])
        low=lower(w[ix]*small[ix])
        x=lower(lower(low*low)/(4*v[ix]))
        f,t=weights(x)
        factor=lower(lower(2*v[ix]/large[ix])*mult)
        terms=lower(lower(t*plus)+lower(f*minus))
        cost.append(rounded(lower(factor*terms)))
    return np.concatenate(cost)


def nominal(z,w,L,alpha,scale):
    # Fast split selector. tanh is not used in the conservative bound.
    v=np.asarray(alpha)[:,None]
    a=np.sqrt(z[:-1])
    b=np.sqrt(z[1:])
    t=w*L[:,None]/(2*np.sqrt(v))
    h=np.tanh(t)
    f=t/np.where(t==0,1,h)+(t==0)
    return float(scale)*2*alpha/L*(((a+b)**2*(t*h)+(a-b)**2*f).sum(axis=1))


def mean_cost(U,lengths,tolerance=F(0)):
    # Exact lower units for the mean at the given binary64 trace values.
    y=[F(float(v)) for v in U]
    vals=[2*max(F(0),abs(x-z)-2*tolerance)**2/b
          for x,z,(a,b) in zip(y,y[1:],lengths)]
    return np.array([int(t*UNIT) for t in vals],dtype=np.int64)
