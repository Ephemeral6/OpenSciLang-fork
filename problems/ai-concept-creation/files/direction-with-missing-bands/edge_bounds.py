"""Post hoc missing-band sensitivity. Ambient bounds are algebra, not imputations."""
from pathlib import Path
import math,json,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import band_change as W
import experiment as E
from boundary import edge_data,errors
def fit(a):
    return ((a-a.mean(-1,keepdims=True))**2).sum(-1)
def range_for(v,unit=.875):
    return None if v<=0 else float(np.sqrt(v/unit))
def describe(a,p,h,l,r,idx):
    # Each boundary has at most one unknown among the targets in this subset.
    rows=errors(p,h,l,r)
    m=len(rows)
    residual=[]
    sse=[];curves={}
    def calc(u):return float(fit(u).sum())
    for k,label in enumerate(("forward","stationary","backward")):
        t=rows[:,k,:]
        missing=np.argwhere(~np.isfinite(t))
        assert len(missing)<=1
        if len(missing):
            i,j=missing[0]
            rest=np.delete(t[i],j)
            c=float(rest.mean()+h[i,j])
            v=t.copy();v[i,j]=rest.mean()
            best=calc(v)
            for g in (-8.,-.8,0.,.6,7.):
                v[i,j]=c+g-h[i,j]
                assert abs(calc(v)-(best+7*g*g/8))<1.e-9
            speed=a[i,:,0]
            d=math.log(speed[1]/speed[0])
            backref=a[i,1,4:]-a[i,0,4:]
            curves[label]=dict(inputs=idx[i].tolist(),band=[630,None,5000][k],center=c,min_sse=best,
                 center_delta_db=float((c*d+backref.mean())*5),db_factor=5*d)
        else:best=calc(t)
        sse.append(best)
    median=sse[1]
    z=dict(n=m,min_sse=sse,min_rmse=np.sqrt(np.array(sse)/(8*m)).tolist(),missing=curves)
    for k,label in ((0,"forward"),(2,"backward")):
        if label not in curves:continue
        center=curves[label]["center"]
        other=sse[2-k]
        allowance=range_for(median-sse[k])
        strong=range_for(median*.81-sse[k])
        peer=range_for(other-sse[k])
        curves[label].update(radius_vs_still=allowance,radius_10=strong,radius_vs_best_other=peer)
        if allowance is not None:
            curves[label]["interval"]=[center-allowance,center+allowance]
            c=curves[label]["center_delta_db"]
            width=allowance*curves[label]["db_factor"]
            curves[label]["interval_db"]=[c-width,c+width]
    return z
def main():
    d,idx,valid,data=edge_data()
    a=d[idx]
    p,h=W.rates(a[:,:,4:],a[:,:,0]).transpose(1,0,2)
    lo,hi=((data[idx[:,1]]-data[idx[:,0]]-np.mean(a[:,1,4:]-a[:,0,4:],axis=1,keepdims=True))/
             (np.log(a[:,1,0])-np.log(a[:,0,0]))[:,None]).T
    out={}
    for k,mask in [("full",valid|~valid),("initial",idx.max(1)<43),("added",idx.max(1)>=43),("both",valid),
                   ("forward_available",np.isfinite(lo)),("backward_available",np.isfinite(hi))]:
        out[k]=describe(a[mask],p[mask],h[mask],lo[mask],hi[mask],idx[mask])
        print(k,out[k])
    earlier=E.read("boundary.json")
    assert np.allclose(earlier["complete"]["summary"]["rmse"],out["both"]["min_rmse"])
    raw=[dict(pair=ix[:2].tolist(),f630=[float(x) if np.isfinite(x) else None for x in data[ix[:2],0]],
               f5000=[float(x) if np.isfinite(x) else None for x in data[ix[:2],1]]) for ix in idx[~valid]]
    W.dump("partial-bands.json",raw)
    out["observed_ranges"]={"lower":[float(np.nanmin(lo)),float(np.nanmax(lo))],"upper":[float(np.nanmin(hi)),float(np.nanmax(hi))]}
    W.dump("sensitivity.json",out)
if __name__=="__main__":main()
