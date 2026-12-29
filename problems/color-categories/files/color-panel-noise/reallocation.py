"""Analytic first two moments for reallocating given group sizes.

A and B must be symmetric. Entries need not be nonnegative.
"""
from fractions import Fraction as F
from itertools import permutations
from math import perm
import numpy as np


def signature(X):
    # Equality patterns in the four indices of X[i,j]*X[k,l].
    d=np.diag(X)
    r=X.sum(axis=1)-d
    tr,off=d.sum(),r.sum()
    a=d@d
    b=d@r
    c=tr*tr-a
    e=(X*X).sum()-a
    f=tr*off-2*b
    g=r@r-e
    h=off*off-4*g-2*e
    return (a,b,c,e,f,g,h)


def moments(X,Y):
    n=len(X)
    assert X.shape==Y.shape==(n,n) and n>=4
    assert np.array_equal(X,X.T) and np.array_equal(Y,Y.T)
    def terms(Z):
        a=np.trace(Z)
        return a,Z.sum()-a
    u,v=terms(X)
    r,s=terms(Y)
    mean=u*r/n+v*s/(n*(n-1))
    second=sum(a*b*times/perm(n,k)
               for a,b,times,k in zip(signature(X),signature(Y),
                                      (1,4,1,2,2,4,1),(1,2,2,2,3,3,4)))
    return mean,second-mean*mean


def contrast(regions,exact=False):
    # Between-area projection matrix / number of languages.
    n=len(regions)
    frac=F if exact else lambda x,y:x/y
    return np.array([[(frac(1,n*regions.count(g)) if g==h else 0)-frac(1,n*n)
                      for h in regions] for g in regions])


def shuffle(K,groups):
    n=len(groups)
    P=contrast(groups)
    observed=(K*P).sum()
    mu,variance=moments(K,P)
    S=np.trace(K)/n
    ref=(len(set(groups))-1)*(S-K.mean())/(n-1)
    assert abs(mu-ref)<5.e-15
    assert variance>=-1.e-18
    return observed,mu,np.sqrt(max(0.,variance))


def exhaustive():
    out=[]
    for n in range(4,8):
        grid=np.arange(n*n).reshape(n,n)
        a=(grid*grid+grid.T*grid.T)%19-9
        b=(grid+grid.T)%7-3
        x=np.array([[F(int(v),7) for v in t] for t in a])
        y=np.array([[F(int(v),3) for v in t] for t in b])
        for name,z in (("arbitrary",y),("regions",contrast([0,0]+[1]*(n-3)+[2],True)),
                       ("constant",np.full_like(y,F(1,3)))):
            mu,var=moments(x,z)
            direct=[(x*z[np.ix_(q,q)]).sum() for q in permutations(range(n))]
            mean=sum(direct)/len(direct)
            expected=sum((q-mean)**2 for q in direct)/len(direct)
            assert (mu,var)==(mean,expected)
            if name=="constant":
                assert var==0
            out.append(dict(n=n,case=name,permutations=len(direct),mean=str(mu),variance=str(var)))
    return out


if __name__=="__main__":
    rows=exhaustive()
    print("exact permutation checks",sum(r["permutations"] for r in rows))
