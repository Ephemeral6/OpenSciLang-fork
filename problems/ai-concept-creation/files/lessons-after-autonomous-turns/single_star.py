"""Test a post-lesson objection to one step on other months.
No participant implementation is run here. See single-star.zh.md."""
from pathlib import Path
import numpy as np
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
import trials as T
import references as R
methods=("D","I","Q","O")
def turns(x):
    b=x.reshape(-1,15,2,3)
    u=b/np.linalg.norm(b,axis=-1,keepdims=True)
    e=np.linalg.norm(np.diff(u,axis=1),axis=-1)**2
    # Triple product in an independent form.
    h=np.stack([u[:,:-2],u[:,1:-1],u[:,2:]],axis=-2)
    den=(e[:,:-1]+e[:,1:]).sum(axis=1)+.26e-6
    z=2*np.linalg.det(h).sum(axis=1)/den
    d=np.diff(u,axis=1)*1000.
    ref=2.*np.sum(np.cross(d[:,:-1],d[:,1:])*u[:,1:-1],axis=(1,3))/(.26+np.sum(d[:,:-1]**2+d[:,1:]**2,axis=(1,3)))
    assert np.allclose(z,ref,rtol=0.,atol=1.e-8)
    assert np.max(abs(ref[:,0]-ref[:,1]-R.vector_turn(x)))<1e-12
    return ref,z,float(np.max(abs(z-ref)))
def counts(values,mask):
    return T.compact("".join(np.array(list(values))[mask]))
def compute(x,t):
    frac=(R.peaks()-t[:,None]-7)%1440
    a=(frac>0.)&(frac<=360.)
    idx=a.sum(1)==1
    first=idx&a[:,0];second=idx&a[:,1]
    assert np.array_equal(R.application(t,R.peaks()),first.astype(int)-second.astype(int))
    active=a.any(1)
    body={}
    for label,s in (("F",T.flat(x)),("R",x)):
        f,f2,err1=turns(s)
        g,g2,err2=turns(s[:,::-1])
        def answers(v):
            inner=(a*v).sum(1)
            outer=((~a)*v).sum(1)
            return dict(D=outer-inner,I=-inner,Q=.25*outer-inner,O=outer)
        z,v=answers(f-g),answers(f2-g2)
        results={k:"".join(T.point(q) for q in w) for k,w in z.items()}
        assert all(results[k]=="".join(T.point(q) for q in w) for k,w in v.items())
        record={side:{k:counts(w,mask) for k,w in results.items()}
                    for side,mask in (("all",idx),("19",first),("18",second))}
        record["extended"]=counts(results["I"],active)
        record["sequence"]={k:"".join(np.array(list(w))[idx]) for k,w in results.items()}
        pairs={}
        for a1,b1 in zip(record["sequence"]["D"],record["sequence"]["I"],strict=True):
            pairs[a1+b1]=pairs.get(a1+b1,0)+1
        record["paired_D_I"]=pairs
        record["max_turn_gap"]=max(err1,err2)
        body[label]=record
    body["sites"]=[19 if x0 else 18 for x0 in first[idx]]
    body["eligible_indices"]=list(map(int,np.flatnonzero(idx)))
    return body
def run():
    data={"seven":compute(*T.learn(3)),"last":compute(*T.next_set(2))}
    controls=T.load("controls.json")["scores"]["3"]
    for month in T.MONTHS:
        x,t,_=T.archive(month)
        data[month]=compute(x,t)
        for k in ("F","R"):
            old=controls[month][k]["phase"]["order"]
            idx=data[month]["eligible_indices"]
            assert "".join(old[i] for i in idx)==data[month][k]["sequence"]["D"]
    for name,t in data.items():
        print(name,len(t["sites"]),{key:[t[key]["all"][m]["wins"] for m in methods] for key in ("R","F")},t["F"]["paired_D_I"])
    summary={}
    for key in ("F","R"):
        means={m:float(np.mean([data[t][key]["all"][m]["accuracy"] for t in T.MONTHS])) for m in methods}
        delta=[data[t][key]["all"]["I"]["accuracy"]-data[t][key]["all"]["D"]["accuracy"] for t in T.MONTHS]
        summary[key]=dict(means=means,delta=delta,one_wins=sum(d>0 for d in delta)>=3 and sum(delta)>0,
                    two_win=sum(d<0 for d in delta)>=3 and sum(delta)<0)
    print(summary)
    T.write("single-star.json",dict(times=R.peaks().tolist(),data=data,summary=summary))
if __name__=="__main__":run()
