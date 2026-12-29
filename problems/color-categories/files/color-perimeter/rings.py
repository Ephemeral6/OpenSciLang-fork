"""Alternating perimeters on the 8 by 40 cylindrical chart.
An edge array lists horizontal rows first, then the seven vertical bands.
"""
from itertools import product
from pathlib import Path
import csv
import sys
import numpy as np


def squares(h,v):
    return v+np.roll(v,-1,axis=1)-h[:-1]-h[1:]


def mixed(s):
    t=s[:-1]-s[1:]
    return t-np.roll(t,-1,axis=1)


def pattern(n=8,k=40):
    return 1-2*(np.indices((n,k)).sum(axis=0)%2)


def operator(height=3,width=3):
    """Rows are oriented alternating sums divided by perimeter length."""
    assert height in (2,3) and width in (2,3)
    idx=np.arange(600)
    h=np.eye(600,dtype=np.int64)[:320].reshape(8,40,-1)
    v=np.eye(600,dtype=np.int64)[320:].reshape(7,40,-1)
    a=squares(h,v)
    if height==3:
        a=a[:-1]-a[1:]
    if width==3:
        a=a-np.roll(a,-1,axis=1)
    z=a.reshape(-1,len(idx))
    size=2*(width+height-2)
    assert np.all(abs(z).sum(axis=1)==size) and np.max(abs(z))==1
    # Independently walk the clockwise boundary starting with the top left.
    direct=np.zeros_like(z)
    for row in range(9-height):
        for c in range(40):
            right=(c+width-1)%40
            bottom=row+height-1
            sequence=([40*row+(c+i)%40 for i in range(width-1)]
                      +[320+40*i+right for i in range(row,bottom)]
                      +[40*bottom+(c+i)%40 for i in reversed(range(width-1))]
                      +[320+40*i+c for i in reversed(range(row,bottom))])
            direct[40*row+c,sequence]=[-1,1]*(size//2)
    np.testing.assert_array_equal(z,direct)
    return z/size


def recover(h,v):
    """Exact constructive decomposition when all eight-edge scores vanish.
    Input integers. Return fields scaled by n*k and an unscaled denominator.
    """
    n,k=h.shape
    assert n%2==k%2==0 and v.shape==(n-1,k)
    s=squares(h,v)
    assert not np.any(mixed(s))
    den=n*k
    p2=s[:,0:1]
    q2=s[0:1,:]-s[0,0]
    np.testing.assert_array_equal(s,p2+q2)
    # A vertical row term and horizontal column term remove all square sums.
    p=p2*(den//2)
    q=-q2*(den//2)
    alt=pattern(n,k)
    g=int((alt*h).sum())
    x=h*den-q-g*alt
    y=v*den-p
    assert not np.any(squares(x,y))
    assert not np.any((x*alt[0]).sum(axis=1))
    u=np.zeros_like(x)
    for c in range(k-1):
        u[0,c+1]=x[0,c]-u[0,c]
    for r in range(n-1):
        u[r+1]=y[r]-u[r]
    np.testing.assert_array_equal(den*h,u+np.roll(u,-1,axis=1)+q+g*alt)
    np.testing.assert_array_equal(den*v,u[:-1]+u[1:]+p)
    return u,p,q,g,den


def verify():
    rng=np.random.default_rng(490)
    def values(shape):
        return rng.integers(-17,18,shape,dtype=np.int64)
    records=[]
    for n,k in ((4,4),(6,8),(8,40)):
        alt=pattern(n,k)
        for g in (0,1,-7):
            for trial in range(20):
                u=values((n,k))
                h=u+np.roll(u,-1,axis=1)+values((n,1))+values((1,k))+g*alt
                v=u[:-1]+u[1:]+values((n-1,1))+values((1,k))
                res=recover(h,v)
                assert res[3]==n*k*g
                h[n//2,0]+=1
                assert np.count_nonzero(mixed(squares(h,v)))>0
            records.append(dict(rows=n,columns=k,gamma=g,trials=20))
    for h,w in product((2,3),repeat=2):
        operator(h,w)
    # Numeric rank as a check only. The text supplies the exact argument.
    M=operator()
    wrap=np.r_[pattern().ravel(),np.zeros(280)]
    assert np.linalg.matrix_rank(M)==234
    assert np.linalg.matrix_rank(np.vstack((M,wrap)))==235
    assert np.all(M@wrap==0.)
    return records


if __name__=="__main__":
    out=Path(sys.argv[1])
    out.mkdir(exist_ok=True,parents=True)
    tests=verify()
    with (out/"checks.csv").open("w",encoding="utf8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(tests[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(tests)
    print("integer reconstructions",sum(r["trials"] for r in tests))
