"""Second enclosure: Taylor series, a uniform polar grid and azimuth boxes.

Use only the eccentricity endpoints from the main CSV. The angle grids and
arithmetic here are separate. Python 3.9+ and NumPy. No transcendental calls.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path
import csv
import sys

import numpy as np

UNIT=419430400
L=10**7
Z=32768
N=768
M=1536
PI0=F(314159265358979,10**14)
PI1=PI0+F(1,10**14)
SQ=np.arange(1,Z+1,dtype=np.int64)**2


def endpoints(h):
    terms=[F((-1)**j,(2*j+1)*h**(2*j+1)) for j in range(13)]
    return sum(terms[:-1]),sum(terms)


def pi_check():
    # Machin identity with alternating-series enclosures.
    a,b=endpoints(5)
    c,d=endpoints(239)
    assert PI0<16*a-4*d<16*b-4*c<PI1


@lru_cache(None)
def trig(j,n):
    if j>n:
        lo,hi=trig(2*n-j,n)
        return -hi,-lo
    assert 0<=j<=n
    def partial(pi,last):
        x=pi*j/(2*n)
        return sum((-x*x)**k/factorial(2*k) for k in range(last+1))
    low=partial(PI1,9)
    high=partial(PI0,10)
    return max(0,int(L*low)),min(L,int(L*high)+1)


def spread(e,c):
    # 9 d^2 = 1 + 8 e^2 (1-c^2)/(1-e^2 c^2).
    den=(UNIT*L)**2-(e*c)**2
    assert den>0
    return isqrt(L**2*(den+8*e**2*(L**2-c**2))//(9*den))


def threshold(e,c):
    # Find smallest scaled b with (1-b)^3(1+e*cos E)^2 <= (6/5)^4.
    a,h=0,L
    s=625*(UNIT*L+e*c)**2
    t=1296*(UNIT*L)**2*L**3
    while a<h:
        mid=(a+h)//2
        if (L-mid)**3*s<=t:
            h=mid
        else:
            a=mid+1
    return a


def confirm(left,right,cos_phi):
    radii=[]
    mass=[]
    assert 2*L**2<2**63 and Z**2*L<2**63 and M*Z<2**63
    for i in range(N):
        ca=trig(i+1,N)[0]
        cb=trig(i,N)[1]
        if 25*right*cb<=11*UNIT*L:
            continue
        b=threshold(right,cb)
        dlo=spread(left,cb)
        dhi=min(L,spread(right,ca)+1)
        assert 0<=dlo<=dhi<=L and 0<b<L
        # Lower bound on the quadratic form for points on the equator.
        equator=(L**2-np.maximum(dlo*cos_phi,dhi*cos_phi))//(2*L)
        assert 0<=equator.min() and equator.max()<=L
        # Reject a polar strip if even its upper z=j/Z cannot satisfy
        # q*(1-z^2)<b. Everything else is allowed.
        cut=Z**2*np.maximum(equator-b,0)//np.maximum(equator,1)
        outside=np.searchsorted(SQ,cut,side="right")
        possible=M*Z-int(outside.sum(dtype=np.int64))
        assert 0<=possible<=M*Z
        rnum=UNIT*L-left*ca
        radii.append(min(14*UNIT*L//25,rnum))
        mass.append(possible*rnum)
    # Check the suffix at the right endpoint of each possible cutoff range.
    assert radii==sorted(radii)
    acc=0
    best=0
    for top,inc in zip(reversed(radii),reversed(mass)):
        acc+=inc
        # Compare P^2 directly with (97/5000)^2.
        lhs=acc**2*(UNIT*L)
        rhs=(2*N*M*Z*UNIT*L)**2*(UNIT*L-top)
        assert 5000**2*lhs<97**2*rhs
        best=max(best,1+isqrt(10**12*lhs//rhs))
    return best


def examples():
    # Narrow a band, s in [500,1000] au. Taylor bounds on cos E.
    e=F(9999,10000)
    lo,hi=F(47,100),F(64,100)
    assert lo**2/2-lo**4/24>F(108,1000)
    assert (1-e)+hi**2/2-hi**4/24+hi**6/720<F(199,1000)
    assert F(199,1000)*5025<1000 and F(108,1000)*F(94,100)*5000>500
    assert 1-F(34,100)**2>F(94,100)**2
    assert 1-e**2<F(33,1000)**2*F(108,1000)*F(18,10)
    assert F(18,10)*F(94,100)*(1-F(373,1000)**2)>F(36,25)
    c=F(7,10)
    upper=(1-e)*c+c**3/6+F(1,25)*2/(e*c)
    assert upper<F(172,1000)
    lower=(hi-lo)*F(108,1000)*F(34,100)
    assert lower/F(172,1000)>F(36,1000)
    print("counterexample conditional probability >",lower/F(172,1000))


def main(path):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    pi_check()
    examples()
    cos_phi=np.array([trig(2*i,M)[1] for i in range(M)],dtype=np.int64)
    edge=11*UNIT//25
    maxima=[]
    with path.open(encoding="ascii",newline="") as stream:
        for row in csv.DictReader(stream):
            a,h=int(row["e_lo"]),int(row["e_hi"])
            assert edge==a<h<=UNIT
            maxima.append(confirm(a,h,cos_phi))
            edge=h
    assert edge==UNIT
    print("second check",len(maxima),"intervals, largest upper ppm",max(maxima))


if __name__=="__main__":
    main(Path(sys.argv[1]))
