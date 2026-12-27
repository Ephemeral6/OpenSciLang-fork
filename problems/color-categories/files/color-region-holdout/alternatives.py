"""Post hoc comparison with direct pooling, median, and nonlinear visual fits."""
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial.distance import cdist

from dataset import load,sectors,PLACES
from evaluate import save
from models import compare,ridge


def kernel(x,y,z,splits,width):
    """Kernel ridge with free intercept and optional linear standardized donor.
    Squared distance is averaged over the nine training-standardized coordinates.
    """
    base=np.full_like(y,np.nan)
    aug=base.copy()
    for train,test in splits:
        u=x[train]
        sd=u.std(axis=0)
        sd[sd<1e-12]=np.inf
        scale=(x-u.mean(axis=0))/sd
        delta=cdist(scale,scale[train],metric="sqeuclidean")/x.shape[1]
        k=np.exp(-delta/(2*width**2))
        k-=k[train].mean(axis=0)
        k-=k.mean(axis=1,keepdims=True)
        truth=y[train]-y[train].mean()
        signal=(z-z[train].mean())/z[train].std()
        K=k[train]+np.eye(len(train))
        solution=cho_solve(cho_factor(K),np.column_stack((truth,signal[train])))
        first,extra=solution.T
        b=(signal[train] @ first)/(1+signal[train] @ extra)
        base[test]=y[train].mean()+k[test] @ first
        aug[test]=base[test]+b*(signal[test]-k[test] @ extra)
        # Directly solve the augmented equation too.
        full=k+np.outer(signal,signal[train])
        verify=cho_solve(cho_factor(full[train]+np.eye(len(train))),truth)
        np.testing.assert_allclose(aug[test],y[train].mean()+full[test] @ verify,rtol=0,atol=1e-11)
    assert np.isfinite(aug).all()
    return np.clip(base,0,1),np.clip(aug,0,1)


def main(archive,lab,locations,out):
    data=load(archive,lab,locations)
    y=data.d10
    splits=list(sectors())
    _,routes=compare(data.x,y,data.areas,splits)
    losses={}
    per_route=[]
    for r in routes:
        z=r.direct
        cal=y[r.fit].mean(axis=0)
        predictions={"mean":z,"median":np.median(y[r.donor],axis=0),
                     "linear_signal":ridge(z[:,None],cal,splits),
                     "visual":r.visual,"augmented":r.augmented}
        for h in [.5,1.,2.]:
            a,b=kernel(data.x,cal,z,splits,h)
            predictions["rbf_"+str(h)]=a
            predictions["rbf_"+str(h)+"_plus"]=b
        for tag,p in predictions.items():
            error=np.abs(y[r.evaluate]-p)
            per_route.append([r.target,r.source,tag,error.mean(),np.mean(error**2)])
            data_loss=losses.setdefault(tag,np.zeros((len(y),2)))
            data_loss[r.evaluate]+=np.column_stack([error.mean(axis=1),(error**2).mean(axis=1)])/3
    save(out,"alternative_routes","target source rule mae mse",per_route)
    rows=[]
    for k,s in losses.items():
        advantage=losses["mean"][:,0]-s[:,0]
        rows.append([k,*s.mean(axis=0),advantage.mean(),sum(advantage>1e-12),
                     *(advantage[data.areas==g].mean() for g in PLACES)])
        print(k,*(round(x,8) for x in rows[-1][1:4]),rows[-1][4])
    save(out,"alternatives","rule mae mse mean_minus_rule better "+" ".join(PLACES),rows)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
