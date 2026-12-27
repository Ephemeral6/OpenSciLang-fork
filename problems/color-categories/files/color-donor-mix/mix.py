"""Finite comparison of donor pairing while holding inclusion probabilities fixed."""
from math import comb,lcm
from pathlib import Path
import csv
import sys

import numpy as np

BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/"color-region-holdout"))
from dataset import load,PLACES
from evaluate import save

EPS=1e-12


def weights(labels):
    groups,ids,size=np.unique(labels,return_inverse=True,return_counts=True)
    g=len(groups)
    assert g>=2 and min(size)>=2
    u,v=np.triu_indices(len(ids),1)
    denominators=np.zeros((g,g),dtype=np.int64)
    for i in range(g):
        for j in range(g):
            denominators[i,j]=(g*comb(int(size[i]),2) if i==j else
                               comb(g,2)*int(size[i])*int(size[j]))
    scale=lcm(*map(int,denominators.ravel()))
    assert scale<2**53 and 10*scale<2**63
    counts=scale//denominators[ids[u],ids[v]]
    same=ids[u]==ids[v]
    mass=np.stack([counts*same,counts*(~same)])
    assert np.all(mass.sum(axis=1)==scale)
    for row in mass:
        inclusion=np.zeros(len(ids),dtype=np.int64)
        np.add.at(inclusion,u,row)
        np.add.at(inclusion,v,row)
        assert np.all(inclusion*(g*size[ids])==2*scale)
    return u,v,mass,scale,denominators,ids


def quantile90(loss,counts,scale):
    order=np.argsort(loss)
    pos=np.searchsorted(np.cumsum(counts[order]),(9*scale+9)//10)
    return loss[order[pos]]


def moment(x,labels):
    # Fixed target cancels. Compute averaged variance components by color pair.
    groups=np.unique(labels)
    g=len(groups)
    parts=[x[labels==a] for a in groups]
    means=np.stack([v.mean(axis=0) for v in parts])
    between=means.var(axis=0).mean()
    correction=np.mean([v.var(axis=0).mean()/(len(v)-1) for v in parts])
    return between,correction,.5*(g*between/(g-1)-correction)


def shuffled(loss,w,rng,n=4999):
    u,v,mass,scale,den,ids=w
    actual=(mass[0]-mass[1]) @ loss/scale
    gaps=[]
    for start in range(0,n,100):
        mix=rng.permuted(np.broadcast_to(ids,(min(100,n-start),len(ids))),axis=1)
        x,y=mix[:,u],mix[:,v]
        coeff=np.where(x==y,1.,-1.)/den[x,y]
        gaps.extend(coeff @ loss)
    arr=np.array(gaps)
    hits=np.sum(arr>=actual-1e-12)
    return [actual,n,arr.mean(),arr.std(),hits,(hits+1)/(n+1)]


def statistics(x,y,w,check=False):
    u,v,mass,scale,_,_=w
    residual=x-y
    a,b=residual[u],residual[v]
    diff=(a+b)/2
    loss=np.mean(abs(diff),axis=1)
    squared=np.mean(diff*diff,axis=1)
    if check:
        opposite=(a*b)<0
        recover=np.minimum(abs(a),abs(b))*opposite
        cancellation=recover.mean(axis=1)
        base=(abs(a).mean(axis=1)+abs(b).mean(axis=1))/2
        np.testing.assert_allclose(base-loss,cancellation,rtol=0,atol=EPS)
        assert abs((mass[0]-mass[1]) @ base/scale)<EPS
    results=[]
    for row in mass:
        values=[row @ loss/scale,quantile90(loss,row,scale),loss[row>0].max(),row @ squared/scale]
        if check:
            values.extend([row @ opposite.mean(axis=1)/scale,row @ cancellation/scale])
        results.append(values)
    return np.array(results),loss

def controls():
    labels=np.repeat([0,1,2],2)
    w=weights(labels)
    for values,expect in [([0,0,1,1,0,0],1/3),([0,1]*3,-1/4),([.5]*6,0)]:
        x=np.array(values,dtype=float)[:,None]
        s,_=statistics(x,np.array([.5]),w,True)
        assert abs(s[0,0]-s[1,0]-expect)<EPS
        assert abs(s[0,3]-s[1,3]-moment(x,labels)[2])<EPS
    assert quantile90(np.arange(2),np.array([9,1]),10)==0
    assert quantile90(np.arange(2),np.array([8,2]),10)==1
    print("controls passed")


def measures(vals):
    return [item for a,b in vals.T for item in (a,b,a-b)]


def head(fields):
    return " ".join(f+"_"+suffix for f in fields for suffix in ["within","mixed","gain"])


def run(archive,lab,loc,out):
    controls()
    out.mkdir(parents=True,exist_ok=False)
    data=load(archive,lab,loc)
    with (BASE/"color-donor-count"/"languages.csv").open(encoding="utf-8",newline="") as stream:
        original={int(r["language"]):float(r["at_two"]) for r in csv.DictReader(stream)}
    rng=np.random.Generator(np.random.PCG64(312))
    metrics=["mae","q90","max","mse","opposite","cancel"]
    indiv,summary,shuffles,decomposition=[],[],[],[]
    full=np.ones(len(data.people),dtype=bool)
    variants=[("primary",data.d10,full),("filtered",data.d10,data.dissimilar & data.distinct),
              ("switch",data.switches,full)]
    variants.extend(("drop_"+g,data.d10,data.areas!=g) for g in PLACES)
    for name,y,include in variants:
        main=name=="primary"
        def report(g,vals):
            delta=vals[:,0,:]-vals[:,1,:]
            summary.append([name,g,len(vals),*measures(vals.mean(axis=0)[:,:4]),
                            *(np.sum(delta[:,j]>EPS) for j in range(3))])
            print(name,g,len(vals),"mae, q90, max, mse gaps",np.round(delta.mean(axis=0)[:4],8),
                  "wins",np.sum(delta[:,:3]>EPS,axis=0))
        all_results=[]
        for target in PLACES:
            ids=np.flatnonzero(include & (data.areas==target))
            if not len(ids):
                continue
            selection=include & (data.areas!=target)
            x=y[selection]
            labs=data.areas[selection]
            w=weights(labs)
            b,c,exact=moment(x,labs)
            values=[]
            losses=[]
            for j in ids:
                result,loss=statistics(x,y[j],w,main)
                values.append(result)
                if main:
                    num,label=data.people[j][:2]
                    assert abs(result[0,0]-original[num])<EPS
                    assert abs((result[0,0]-result[1,0])-(result[1,5]-result[0,5]))<EPS
                    indiv.append([num,label,target,*measures(result)])
                    losses.append(loss)
                assert abs(result[0,3]-result[1,3]-exact)<EPS
            a=np.array(values)
            if main:
                report(target,a)
                shuffles.append([target,*shuffled(np.mean(losses,axis=0),w,rng)])
                decomposition.append([target,len(x),*np.sum(w[2]>0,axis=1),b,c,exact,
                                      *measures(a.mean(axis=0)[:,4:])])
            all_results.extend(values)
        report("all",np.array(all_results))
    save(out,"language","language name area "+head(metrics),indiv)
    save(out,"summary","variant target languages "+head(metrics[:4])+" lower_mae lower_q90 lower_max",summary)
    save(out,"shuffles","target gain permutations null_mean null_sd at_least upper_plus_one",shuffles)
    save(out,"decomposition","target donor_languages within_sets mixed_sets between correction "
         "predicted_mse_gain "+head(metrics[4:]),decomposition)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
