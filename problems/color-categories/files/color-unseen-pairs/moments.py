"""Exact split averaging for a linear prediction of pair averages.

Arrays have one row per test item and one column per unordered respondent
pair. No identifiers or respondent-level quantities are written to disk.
"""
from itertools import combinations
from math import comb
import numpy as np


def indices(n):
    assert n >= 4
    return np.triu_indices(n,1)


def incident(n):
    i,j=indices(n)
    H=np.zeros((len(i),n))
    H[np.arange(len(i)),i]=1
    H[np.arange(len(j)),j]=1
    return H


def overlap(X,Y,H,XH=None,YH=None):
    """Mean product for ordered pairs of pairs sharing 0, 1 and 2 vertices."""
    r,n=H.shape
    assert X.shape==Y.shape and r==X.shape[1]==comb(n,2)
    if XH is None:
        XH=X@H
    if YH is None:
        YH=Y@H
    both=np.einsum('ij,ij->i',X,Y)
    one=np.einsum('ij,ij->i',XH,YH)-2*both
    zero=X.sum(axis=1)*Y.sum(axis=1)-both-one
    return np.stack([zero/(r*comb(n-2,2)),one/(2*r*(n-2)),both/r])


def averaged(X,m):
    """Second or cross moment of averages using the same m IDs."""
    return (comb(m-2,2)*X[0]+2*(m-2)*X[1]+X[2])/comb(m,2)


def risk(aa,bb,ab,m,t,same=False):
    """Predictions use m IDs, targets use t IDs, disjoint unless same."""
    if same:
        assert m==t
    return averaged(aa,m)+averaged(bb,t)-2*(averaged(ab,m) if same else ab[0])


def balanced(A,B,n):
    H=incident(n)
    AH,BH=A@H,B@H
    return (overlap(A,A,H,AH,AH),overlap(B,B,H,BH,BH),overlap(A,B,H,AH,BH))


def literal(A,B,n,m,t,same=False):
    """Enumerate every labelled assignment, including a possible unused set."""
    p=tuple(combinations(range(n),2))
    full=set(range(n))
    def cols(s):
        return [j for j,(x,y) in enumerate(p) if {x,y}<=s]
    loss=[]
    for ids in combinations(range(n),m):
        x=set(ids)
        pred=A[:,cols(x)].mean(axis=1)
        for test in ([x] if same else combinations(sorted(full-x),t)):
            truth=B[:,cols(set(test))].mean(axis=1)
            loss.append((pred-truth)**2)
    return np.array(loss).mean(axis=0)


def checks():
    rng=np.random.default_rng(2718)
    for n in (4,6,8):
        r=comb(n,2)
        A=rng.normal(size=(4,r))
        B=rng.normal(size=(4,r))
        A[0]=2
        B[0]=-1
        A[1]=B[1]
        moments=balanced(A,B,n)
        pairs=[set(p) for p in combinations(range(n),2)]
        for got,(X,Y) in zip(moments,((A,A),(B,B),(A,B))):
            for q in range(3):
                terms=[X[:,i]*Y[:,j] for i,a in enumerate(pairs)
                       for j,b in enumerate(pairs) if len(a&b)==q]
                np.testing.assert_allclose(got[q],np.mean(terms,axis=0),atol=2e-13,rtol=0)
        for m in range(2,n-1):
            for t,same in [(n-m,False),(m,True),(2,False)]:
                res=risk(*moments,m,t,same)
                assert abs(res[0]-9)<1.e-13
                if same:
                    assert abs(res[1])<1.e-13
                direct=literal(A,B,n,m,t,same)
                np.testing.assert_allclose(res,direct,atol=1e-13,rtol=0)
    print("Pair overlap and split enumeration passed.")


if __name__=="__main__":
    checks()
