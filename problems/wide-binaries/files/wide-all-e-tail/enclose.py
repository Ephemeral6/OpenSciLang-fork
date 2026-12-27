"""An integer enclosure for the Kepler projection tail P(u > 6/5).

Python 3.9+ standard library. Inputs are integer endpoints in units of 1/Q.
No floating point controls a comparison. The last column rounds a probability
UP to parts per million. An interval missing the target triggers subdivision.
"""
from functools import lru_cache
from math import isqrt
from pathlib import Path
import argparse
import csv

Q=25*(1<<24)
CRIT=11*Q//25
RMAX=Q-CRIT
PPM=10**6


def ceildiv(a,b):
    return -(-a//b)


def icbrt(value):
    """Floor of the nonnegative cube root."""
    x=1 << ceildiv(value.bit_length(),3)
    while True:
        y=(2*x+value//(x*x))//3
        if y>=x:
            assert x**3<=value<(x+1)**3
            return x
        x=y


@lru_cache(None)
def cosine(k,n):
    """Enclose Q*cos(k*pi/(2*n)) by successive half angles."""
    assert 0<=k<=2*n and n>=1 and n&(n-1)==0
    if k>n:
        a,b=cosine(2*n-k,n)
        return -b,-a
    if k==0:
        return Q,Q
    if k==n:
        return 0,0
    a,b=cosine(k,n//2)
    return (isqrt((Q+a)*Q//2),min(Q,isqrt((Q+b)*Q//2)+1))


def gap(e,c):
    """Floor Q times the gap between the nonzero eigenvalues."""
    # m = (1-e^2)/(1-e^2*cos^2(E)), scaled via e,c in units 1/Q.
    den=Q**4-e*e*c*c
    assert den>0
    num=(Q**2-e*e)*Q**2
    assert 0<=num<=den
    return isqrt(Q**2*(9*den-8*num)//(9*den))


def angular(b,dlo,dhi,azimuth):
    # b is an upper bound on the quadratic threshold times Q.
    # dlo and dhi enclose the eigenvalue gap times Q.
    acc=0
    for c in azimuth:
        # c is an upper bound on Q*cos(2 phi).
        q=(Q**2-c*(dhi if c>=0 else dlo))//(2*Q)
        if q>b:
            acc+=isqrt((q-b)*Q**2//q)
    cap=Q-acc//len(azimuth)
    # Keeping just the component on the larger principal axis also suffices.
    axis=isqrt(2*b*Q**2//(Q+dlo))+1
    return min(cap,axis)


def cells(lo,hi,n,m):
    """For each E cell return an upper cutoff and numerator weight."""
    azimuth=[cosine(2*j,m)[1] for j in range(m)]
    for i in range(n):
        clo=cosine(i+1,n)[0]
        chi=cosine(i,n)[1]
        high=ceildiv(hi*chi,Q)
        if high<=CRIT:
            break
        radius=Q-lo*clo//Q
        b=Q-icbrt(Q**3*(36*Q)**2//(25*(Q+high))**2)
        # Gap increases with e and decreases with cos E.
        low_gap=gap(lo,chi)
        high_gap=min(Q,gap(hi,clo)+1)
        assert 0<=low_gap<=high_gap<=Q and 0<=b<=Q
        f=angular(b,low_gap,high_gap,azimuth)
        yield min(radius,RMAX),radius*f


def interval(lo,hi,n,m):
    """All cutoffs. A suffix starting at j uses the j-th cutoff maximum."""
    data=list(cells(lo,hi,n,m))
    assert all(b[0]>=a[0] for a,b in zip(data,data[1:]))
    best=(0,-1,0,0)
    mass=0
    for j in range(len(data)-1,-1,-1):
        end,weight=data[j]
        mass+=weight
        # upper^2 = mass^2 Q / [(2 n Q^2)^2 (Q-end)].
        a=(PPM*mass)**2*Q
        b=(2*n*Q**2)**2*(Q-end)
        bound=isqrt(a//b)+1
        assert a<=bound**2*b
        best=max(best,(bound,j,end,mass))
    ppm,j,end,mass=best
    return [lo,hi,n,m,len(data),j,end,mass,ppm]


FIELDS="e_lo e_hi phase_n azimuth_n nonzero worst_first max_cutoff numerator_sum upper_ppm".split()


def partition(limit=19400):
    pending_intervals=[(CRIT,Q,0)]
    while pending_intervals:
        lo,hi,depth=pending_intervals.pop()
        if depth>18:
            raise RuntimeError("uncovered interval "+str((lo,hi)))
        n=128 if depth<6 else 256 if depth<9 else 512 if depth<12 else 1024
        m=n
        entry=interval(lo,hi,n,m)
        if entry[-1]<limit:
            yield entry
        else:
            mid=(lo+hi)//2
            assert lo<mid<hi
            pending_intervals.extend([(mid,hi,depth+1),(lo,mid,depth+1)])


def verify(rows,limit=19400):
    boundary=CRIT
    for r in rows:
        lo,hi,n,m=r[:4]
        assert lo==boundary and lo<hi<=Q and 1<=n<=8192 and 1<=m<=8192
        assert r==interval(lo,hi,n,m) and r[-1]<limit
        boundary=hi
    assert boundary==Q


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("path",type=Path)
    parser.add_argument("--check",action="store_true")
    a=parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    if a.check:
        with a.path.open(encoding="ascii",newline="") as f:
            stream=csv.reader(f)
            assert next(stream)==FIELDS
            rows=[list(map(int,r)) for r in stream]
        verify(rows)
    else:
        rows=list(partition())
        with a.path.open("x",encoding="ascii",newline="") as f:
            w=csv.writer(f,lineterminator="\n")
            w.writerow(FIELDS)
            w.writerows(rows)
    print("intervals",len(rows),"cells",sum(r[4] for r in rows),
          "largest ppm",max(r[-1] for r in rows))
    print("largest row",max(rows,key=lambda r:r[-1]))


if __name__=="__main__":
    main()
