"""Check the boundary prediction using only the development side of the original file."""
from pathlib import Path
import sys,json,math
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import band_change as W
from edge_inventory import raw,triples,GRID
import experiment as E

def edge_data():
    d=E.training(3)
    rows=raw(True)
    existing=np.array([[r[k] for k in GRID] for r in rows])
    assert np.max(abs(existing-d[:,4:]))<1.e-11
    out=np.array([[r.get(630,np.nan),r.get(5000,np.nan)] for r in rows])
    idx=triples()
    valid=np.isfinite(out[idx[:,:2]]).all((1,2))
    assert sum(valid)==13
    assert np.isfinite(out[idx[valid]]).all()
    return d,idx,valid,out
def errors(p,h,lo,hi):
    f=np.c_[lo,p[:,:7]]-h
    r=np.c_[p[:,1:],hi]-h
    return np.stack((f,p-h,r),axis=1)
def decomposition(p,h,lo,hi):
    """Return 2J, energy, cross, re-centering adjustment and actual preference."""
    z=errors(p,h,lo,hi)
    center=8*(z[:,2].mean(1)**2-z[:,0].mean(1)**2)
    direct=np.sum(W.demean(z)**2,axis=2)
    cross=2*(lo*h[:,0]-hi*h[:,-1])
    energy=p[:,7]**2+hi**2-lo**2-p[:,0]**2
    d=2*W.stat(p,h)
    return np.stack((d,energy,cross,-center,direct[:,2]-direct[:,0]),axis=1)
def compare(mse):
    rmse=np.sqrt(mse.mean(0))
    omit=np.sqrt((mse.sum(axis=0)-mse)/(len(mse)-1))
    def win(j):
        return all(rmse[i]>0 and rmse[j]<=.9*rmse[i] and np.all(omit[:,j]<omit[:,i]) for i in range(3) if i!=j)
    return dict(rmse=rmse.tolist(),per_row_mse=mse.tolist(),omit_rmse=omit.tolist(),
           forward=win(0),backward=win(2),forward_pairs=[int(np.sum(mse[:,0]<mse[:,j])) for j in (1,2)],
           backward_pairs=[int(np.sum(mse[:,2]<mse[:,j])) for j in (1,0)])
def analyze(p,h,l,r,idx):
    d=decomposition(p,h,l,r)
    z=errors(p,h,l,r)
    mse=np.mean(W.demean(z)**2,axis=2)
    summary=compare(mse)
    assert np.max(abs(d[:,:4].sum(1)-d[:,4]))<1.e-9
    zero=np.zeros(len(p))
    raw=decomposition(p,h,zero,zero)
    interior=W.shifted(p,h)
    dates=[]
    for q in range(len(p)):
        dates.append(dict(inputs=idx[q].tolist(),J=d[q,0]/2,lower=l[q],higher=r[q],
                       terms=d[q].tolist(),zero=raw[q].tolist()))
    x,y=np.sign(d[:,0]),np.sign(d[:,4])
    a,b=d.sum(0)[[0,4]]
    mask=np.arange(len(p))
    return dict(n=len(p),summary=summary,totals=d.sum(0).tolist(),positive=int(sum(x>0)),
                actual_forward=int(sum(y>0)),agree=int(sum(x==y)),ties=int(sum((x==0)|(y==0))),
                min_abs=float(abs(d[:,[0,4]]).min()),aggregate_match=bool(a*b>0),
                omit_agree=int(sum((a-d[:,0])*(b-d[:,4])>0)),
                omit_original=[float(v) for v in a-d[:,0]],omit_actual=[float(v) for v in b-d[:,4]],
                middle_six=interior,uncentered=np.sqrt((z*z).mean((0,2))).tolist(),
                zero_totals=raw.sum(0).tolist(),per_row=dates)
def control():
    a=np.zeros((2,8));a[:,2]=1.
    h=np.zeros_like(a);h[0,3]=1.;h[1,1]=1.
    p,v=W.demean(a),W.demean(h)
    lo=hi=np.zeros(2)-1./8.
    d=decomposition(p,v,lo,hi)
    assert np.allclose(d[:,0],[2.,-2.]) and np.allclose(d[:,4],[2.,-2.])
    other=decomposition(p,v,lo+np.array([3.,0.]),hi+np.array([0.,3.]))
    assert np.array_equal(other[:,0],d[:,0]) and np.all(other[:,4]*d[:,4]<0)
    return dict(known=d.tolist(),edited=other.tolist())
def compute():
    s=control()
    d,idx,valid,data=edge_data()
    out=dict(controls=s,excluded=idx[~valid].tolist(),triples=idx.tolist())
    # Only extra bands that enter the analysis are distributed.
    signed=[]
    for r in sorted(set(idx[valid,:2].ravel())):
        signed.append([int(r),*data[r].tolist()])
    W.dump("boundary-inputs.json",signed)
    for k,ok in [("complete",valid),("initial",valid&(idx.max(1)<43)),("added",valid&(idx.max(1)>=43))]:
        i=idx[ok]
        a=d[i]
        p,h=W.rates(a[:,:,4:],a[:,:,0]).transpose(1,0,2)
        first=a[:,0];second=a[:,1]
        den=np.log(second[:,0])-np.log(first[:,0])
        lo,hi=((data[i[:,1]]-data[i[:,0]]-np.mean(second[:,4:]-first[:,4:],axis=1,keepdims=True))/den[:,None]).T
        result=analyze(p,h,lo,hi,i)
        out[k]=result
        print(k,result["n"],result["totals"],result["summary"]["rmse"],result["summary"]["forward_pairs"],result["summary"]["backward_pairs"],result["agree"],result["omit_agree"])
    W.dump("boundary.json",out)
if __name__=="__main__":compute()
