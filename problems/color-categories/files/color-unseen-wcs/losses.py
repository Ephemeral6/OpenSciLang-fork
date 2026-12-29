"""Linear predictions for disjoint samples of speakers.
Methods using pair columns and using only second moments are checked against
each other. No Monte Carlo draws.
"""
from math import comb
import numpy as np
from inputs import incident,averaged,balanced,risk,sectors


def maps(X,folds):
    # A test prediction on any response vector y is L @ (R @ y[tr]).
    for tr,te in folds:
        mu=X[tr].mean(axis=0)
        sd=X[tr].std(axis=0)
        assert np.all(sd>1.e-12)
        Z=np.column_stack((np.ones(len(X)),(X-mu)/sd))
        Q,T=np.linalg.qr(Z[tr],mode="reduced")
        assert np.linalg.cond(T)<1.e5
        yield tr,te,Z[te],np.linalg.solve(T,Q.T)


def pair_predictions(mapping,B):
    A=np.empty_like(B)
    count=np.zeros(len(B))
    for tr,te,L,R in mapping:
        A[te]=L@(R@B[tr])
        count[te]+=1
    assert (count==1).all() and np.isfinite(A).all()
    return A


def primary_loss(mapping,sample):
    B=sample.B
    A=pair_predictions(mapping,B)
    n=sample.n
    aa,bb,ab=balanced(A,B,n)
    losses=risk(aa,bb,ab,5,5)
    assert losses.min()>-1.e-12
    # Any disjoint test size >=2 gives the same gain at a fixed training size.
    vals=dict(mse=losses.mean(),same=risk(aa,bb,ab,5,5,True).mean(),
              full=((A.mean(axis=1)-B.mean(axis=1))**2).mean())
    for m in range(2,9):
        vals["train"+str(m)]=risk(aa,bb,ab,m,2).mean()
    return A,losses,vals


def gram(sample):
    """For every two edges, cross-products conditional on 0, 1, 2 common IDs."""
    B=sample.B
    n=sample.n
    K=comb(n,2)
    row=B.sum(axis=1)
    same=B @ B.T
    index=B@incident(n)
    one=index @ index.T-2*same
    neither=np.outer(row,row)-same-one
    return np.stack((neither/(K*comb(n-2,2)),one/(2*K*(n-2)),same/K))


def average_gram(samples):
    S=np.zeros((3,600,600))
    for p in samples:
        S+=gram(p)
    return S/len(samples)


def score(mapping,mom,m=5,t=5):
    # E[f^2]+E[y^2]-2E[f*y] via the edge-by-edge moment matrices.
    train=averaged(mom,m)
    test=averaged(mom,t).diagonal()
    cross=mom[0]
    ans=np.empty_like(test)
    for tr,te,L,R in mapping:
        cov=R@train[np.ix_(tr,tr)] @ R.T
        sq=np.einsum("ij,ij->i",L@cov,L)
        z=cross[np.ix_(te,tr)] @ R.T
        ab=np.einsum("ij,ij->i",L,z)
        ans[te]=sq+test[te]-2*ab
    assert np.isfinite(ans).all() and ans.min()>-1.e-12
    return ans


def validate():
    folds=list(sectors())
    assert all(len(te)==60 and len(tr)==517 for tr,te in folds)
    # Constant and null responses must have zero prediction error.
    X=np.column_stack([np.arange(600.),np.arange(600.)**2])
    projection=list(maps(X,folds))
    for v in (0.,.75):
        B=np.full((600,45),v)
        np.testing.assert_allclose(pair_predictions(projection,B),B,atol=5.e-14,rtol=0)
    # A constant new column is redundant when an intercept is present.
    rng=np.random.default_rng(883)
    y=rng.normal(size=600)
    for tr,te,L,R in projection:
        Z=np.column_stack((X,X[:,0]*0+1,np.ones(600)))
        est=Z[te]@np.linalg.lstsq(Z[tr],y[tr],rcond=None)[0]
        np.testing.assert_allclose(est,L@(R@y[tr]),atol=3.e-10,rtol=0)
