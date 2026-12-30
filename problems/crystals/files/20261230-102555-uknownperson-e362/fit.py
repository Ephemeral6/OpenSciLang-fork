"""Pre-freeze training only on P=1..16, in integer-weight units."""
from models import *
import numpy as np
from scipy.optimize import linprog
def solve():
    data=train()
    base=[-8610634925622,435150992,-310869,0,-69672,-1880,0]
    assert digest(base)['sha256']==read('input/freeze.json')['laws']['E']['sha256']
    X=[values(s) for s,e in data]
    y=np.array([float((e-prediction(base,x))*10**12) for x,(_,e) in zip(X,data)])
    X=np.array(X,float)
    fits={'E_old':digest(base)}
    for key,ids in {'E':[0,1,2,4,5],'G':[0,1,2,3,4,5],'H':[0,1,2,4,5,6],'J':[0,1,2,3,4,5,6]}.items():
        x=X[:,ids]; total=len(data)
        fit=linprog([0]*len(ids)+[1],np.c_[np.vstack([x,-x]),-np.ones(total*2)],np.r_[y,-y],bounds=(None,None),method='highs')
        assert fit.success
        for name,delta in [(key,fit.x[:-1]),(key+'_ls',np.linalg.lstsq(x,y,rcond=None)[0])]:
            w=np.array(base,dtype=np.int64)
            w[ids]+=np.rint(delta).astype(np.int64)
            r=y-X@(w-base)
            fits[name]=dict(digest(w),train_max=float(abs(r).max()/1e12),train_rms=float(np.mean(r*r)**.5/1e12))
            print(name,w.tolist(),fits[name]['bytes'],fits[name]['train_max'],fits[name]['train_rms'])
    w=fits['H']['weights'][:];w[-1]=0;fits['drop']=digest(w)
    return fits
if __name__=='__main__':
    res=solve()
    with open('fits.json','x') as f:json.dump(res,f,indent=2)
