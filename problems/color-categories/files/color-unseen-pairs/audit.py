"""Check actual designs against direct small-subset refits, and measure
the contribution of the new predictor under constant shrinkage."""
import csv
from itertools import combinations
from math import comb
from pathlib import Path
import sys
import numpy as np
from features import features,folds,design,save
from moments import balanced,risk,indices
from rotation import matrix


def check_predictions(Z,B,splits):
    # QR on raw features, no standardization. Solve the 435 columns together.
    Z=np.column_stack((np.ones(len(Z)),Z))
    out=np.empty_like(B)
    for k,tr,te in splits:
        q,r=np.linalg.qr(Z[tr],mode="reduced")
        coef=np.linalg.solve(r,q.T@B[tr])
        out[te]=Z[te]@coef
    return out


def verify_small(Z,B,splits):
    # All 70 ways to divide the first 8 complete IDs into 4+4.
    # Derive the training and test fields separately. Directly solve
    # for each training split on every sector with a single response column.
    Z=np.column_stack((np.ones(len(Z)),Z))
    p,q=indices(30)
    b=B[:,q<8]
    rr,ss=indices(8)
    outcomes=[]
    actual=np.empty_like(b)
    for k,tr,te in splits:
        actual[te]=Z[te]@np.linalg.lstsq(Z[tr],b[tr],rcond=None)[0]
    mean_risk=risk(*balanced(actual,b,8),4,4)
    for ids in combinations(range(8),4):
        mask=np.isin(rr,ids)&np.isin(ss,ids)
        other=~np.isin(rr,ids)&~np.isin(ss,ids)
        y=b[:,mask].mean(axis=1)
        z=b[:,other].mean(axis=1)
        pred=np.zeros(len(y))
        for k,tr,te in splits:
            beta=np.linalg.lstsq(Z[tr],y[tr],rcond=None)[0]
            pred[te]=Z[te]@beta
        outcomes.append((pred-z)**2)
    assert len(outcomes)==comb(8,4)
    dev=abs(mean_risk-np.mean(outcomes,axis=0))
    assert dev.max()<3.e-12
    return dev.max()


def run(raw,out):
    ii,jj,hue,V,F,J,C,B=features(raw)
    splits=list(folds(ii,jj,hue))
    models=design(V,F,J,C)
    W=matrix(30,15,False)
    W0=matrix(30,15,True)
    def bilinear(a,b,w):
        return np.einsum("ij,ij->i",a@w,b)
    with (out/"comparison.csv").open() as f:
        records=list(csv.DictReader(f))
    assert [(row["chip_a"],row["chip_b"]) for row in records]==list(zip(ii,jj))
    pred=[]
    target=bilinear(B,B,W)
    cross=B@W0
    for name in ("F","P"):
        X=models[name]
        small=verify_small(X,B,splits)
        A=check_predictions(X,B,splits)
        pred.append(A)
        loss=bilinear(A,A,W)+target-2*np.einsum("ij,ij->i",A,cross)
        base=np.array([float(row["mse_"+name]) for row in records])
        dev=max(abs(loss-base))
        print(name,"8 IDs",small,"30 IDs",dev)
        assert dev<1.e-12
    d=pred[1]-pred[0]
    linear=2*(bilinear(d,B,W0)-bilinear(d,pred[0],W))
    square=bilinear(d,d,W)
    ref=np.array([float(row["gain"]) for row in records])
    assert max(abs(linear-square-ref))<1.e-12
    rows=[]
    for name,mask in [("all",np.ones(len(ii),dtype=bool))]+[(str(k),te) for k,tr,te in splits]:
        a=linear[mask].mean()
        b=square[mask].mean()
        assert b>0.
        lam=np.clip(a/(2*b),0,1)
        rows.append(dict(sector=name,edges=int(mask.sum()),linear=a,square=b,
                         gain=a-b,best_fraction=lam,best_gain=lam*(a-b*lam)))
    print(rows[0])
    save(out,"shrinkage",rows)
    # Leave one complete target ID out, using 14 and 15 of the remaining 29.
    p,q=indices(30)
    test=[]
    for i in range(30):
        mask=(p!=i)&(q!=i)
        y=B[:,mask]
        F,P=[risk(*balanced(A[:,mask],y,29),14,15).mean() for A in pred]
        test.append(F-P)
    # Leave one test colour out of the final score only, keeping fits unchanged.
    restricted=[ref[(ii!=v)&(jj!=v)].mean() for v in np.union1d(ii,jj)]
    rows=[]
    for case,arr in (("remove_ID",test),("remove_score_colour",restricted)):
        rows.append(dict(case=case,n=len(arr),favourable=sum(x>1.e-12 for x in arr),
                         minimum=min(arr),maximum=max(arr),mean=np.mean(arr)))
    print(rows)
    save(out,"omissions",rows)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]))
