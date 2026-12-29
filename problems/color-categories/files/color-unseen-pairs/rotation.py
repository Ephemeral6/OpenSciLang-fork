"""Post hoc. Integrate all origins of the sectors. Use a second OLS and
moment calculation for the incremental effect of one variable."""
from math import comb
from pathlib import Path
import sys
import numpy as np
from features import features,LANGUAGE,save
from moments import incident

N=30
M=15


def matrix(n,m,disjoint):
    # W[p,q] is the chance of selecting respondent pairs p and q by
    # first splitting the IDs, then drawing one pair from each subset
    # (disjoint), or both pairs independently from the training subset.
    H=incident(n)
    k=(H @ H.T).astype(int)
    r=comb(n,2)
    if disjoint:
        weights=[1/(r*comb(n-2,2)),0.,0.]
    else:
        a=r*comb(m,2)
        weights=[comb(m-2,2)/(a*comb(n-2,2)),(m-2)/(a*(n-2)),1/a]
    W=np.array(weights)[k]
    np.testing.assert_allclose(W.sum(),1,rtol=0,atol=3.e-14)
    return W


def integrate(data,blocks=8):
    ii,jj,hue,V,F,J,C,B=data
    X=np.column_stack([V,F])
    standard=(X-X.mean(axis=0))/X.std(axis=0)
    Z=np.column_stack((np.ones(len(X)),standard))
    v=J@LANGUAGE
    # Global scaling is just an invertible change of basis for unpenalized
    # regression with intercept. The primary run uses training scales.
    W=matrix(N,M,False)
    W0=matrix(N,M,True)
    cache={}
    def single(test):
        key=np.packbits(test).tobytes()
        if key in cache:
            return cache[key]
        used=np.unique(np.r_[ii[test],jj[test]])
        tr=~(np.isin(ii,used)|np.isin(jj,used))
        z=Z[tr]
        U=np.column_stack([v[tr],B[tr]])
        coef=np.linalg.solve(z.T@z,z.T@U)
        r=U[:,0]-z@coef[:,0]
        beta=(r@B[tr])/(r@r)
        delta=v[test]-Z[test]@coef[:,0]
        # Increment in predictions = delta times the vector of slopes beta.
        # Gain = -2 delta E[beta*(pred-truth)] - delta^2 E[beta^2].
        wb=W@beta
        response=Z[test]@(coef[:,1:]@wb)
        observed=B[test]@(W0@beta)
        loss=2*delta@(observed-response)-(delta@delta)*(beta@wb)
        row=(loss,test.sum(),tr.sum())
        cache[key]=row
        return row
    vals=blocks*hue
    cuts=np.unique(np.r_[0.,vals%1,1.])
    assert np.diff(cuts).min()>1.e-10
    result=[]
    for lo,hi in zip(cuts,cuts[1:]):
        # Increase the angular origin from 0 to a whole sector.
        labels=np.floor(vals-(lo+hi)/2).astype(int)%blocks
        gains,ne,nt=map(np.array,zip(*(single(labels==s) for s in range(blocks))))
        assert ne.sum()==len(ii) and min(ne)>0 and min(nt)>Z.shape[1]+1
        result.append(dict(start_deg=360*lo/blocks,stop_deg=360*hi/blocks,
                           share=hi-lo,gain=gains.sum()/len(ii),
                           sector_mean=np.mean(gains/ne),positive=int((gains>0).sum()),
                           fewest_training=int(min(nt))))
    print("sector fits",len(cache))
    return result


def report(rows):
    p=np.array([r["share"] for r in rows])
    assert abs(sum(p)-1)<1.e-12
    allrows=[]
    for label in ("gain","sector_mean"):
        d=np.array([r[label] for r in rows])
        order=np.argsort(d)
        def quantile(f):
            return d[order[np.searchsorted(np.cumsum(p[order]),f)]]
        out=dict(weight=label,intervals=len(rows),min=d.min(),
                 q25=quantile(.25),median=quantile(.50),q75=quantile(.75),
                 max=d.max(),mean=d@p,share_better=p[d>1.e-12].sum(),
                 share_worse=p[d<-1.e-12].sum())
        print(label,out)
        allrows.append(out)
    return allrows


def run(raw,out):
    rows=integrate(features(raw))
    import csv
    with (out/"variants.csv").open() as f:
        scores={r["case"]:r for r in csv.DictReader(f)}
    for name,angle in (("primary",0.),("shift",22.5)):
        row=next(r for r in rows if r["start_deg"]<=angle<r["stop_deg"])
        for key,t in (("gain","gain"),("sector_mean","equal_sector")):
            assert abs(row[key]-float(scores[name][t]))<1.e-12
    save(out,"angles",rows)
    save(out,"rotation",report(rows))


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
