"""Team the two English samples or place one on each side.
For each draw the same donor pair forecasts every edge on the chart.
"""
from pathlib import Path
import sys
import numpy as np
from design import save, prepared, distances, admitted, edges, tests

PAIRS=[(0,1),(2,3),(0,2),(1,3),(0,3),(1,2)]
NAMES=("AB","CD","AC","BD","AD","BC")
TOL=1.e-12


def compare(X,y):
    preds=np.stack([(X[i]+X[j])/2 for i,j in PAIRS])
    mu=X.mean(axis=0)
    abs_err=abs(preds-y)
    mse=(preds-y)**2
    h=abs(preds[::2]-preds[1::2])/2
    u=abs(y-mu)
    d=np.maximum(u,h)
    np.testing.assert_allclose(d,(abs_err[::2]+abs_err[1::2])/2,atol=2.e-14,rtol=0)
    gap=d[0]-d[1:].mean(axis=0)
    sq=h[0]**2-(h[1]**2+h[2]**2)/2
    assert max(abs(gap-(abs_err[:2].mean(axis=0)-abs_err[2:].mean(axis=0))))<1.e-13
    assert max(abs(sq-(mse[:2].mean(axis=0)-mse[2:].mean(axis=0))))<1.e-13
    return preds,mu,abs_err,gap,sq


def score(X,y):
    preds,mu,L,diff,sq=compare(X,y)
    ae=L.mean(axis=1)
    small=y<preds.min(axis=0)-TOL
    large=y>preds.max(axis=0)+TOL
    outer=small|large
    assert np.all(abs(diff[outer])<=TOL)
    return dict(edges=len(y),target=y.mean(),grand=mu.mean(),ensemble=abs(y-mu).mean(),
                grouped=ae[:2].mean(),split=ae[2:].mean(),gain=diff.mean(),
                worst_grouped=max(ae[:2]),worst_split=max(ae[2:]),
                tail_gain=max(ae[:2])-max(ae[2:]),mse_gain=sq.mean(),
                lower=int(small.sum()),higher=int(large.sum()),
                better=int((diff>TOL).sum()),worse=int((diff<-TOL).sum()),
                tie=int((abs(diff)<=TOL).sum()))


def controls():
    tests()
    for sl in (PAIRS[:2],PAIRS[2:]):
        assert all(sum(i in pair for pair in sl)*2==len(sl) for i in range(4))
    X=np.array([[0.,0.],[0.,1.],[1.,0.],[1.,1.]])
    a=score(X,np.array([.5,.5]))
    b=score(X,np.array([1.,1.]))
    assert a["better"]==1 and a["worse"]==1 and b["tie"]==2
    assert a["mse_gain"]==b["mse_gain"]
    assert score(np.ones_like(X),np.array([0.,1.]))["tie"]==2


def alternatives(data,mask,rank,out):
    cases=[
        ("five-neighbours",5,10,mask,False,False),
        ("twenty-neighbours",20,10,mask,False,False),
        ("mutual",10,10,mask,True,False),
        ("five-same",10,5,mask,False,False),
        ("five-more",10,5,admitted(data,5),False,False),
        ("all-id-same",10,0,mask,False,False),
        ("all-id-full",10,0,admitted(data,1),False,False),
        ("rows",10,10,mask,False,True)]
    extra=[]
    for name,k,n,valid,both,raw in cases:
        ij=edges(rank,valid,k,both)
        arr=np.stack([distances(g,ij,n,raw) for g in data])
        extra.append(dict(case=name,**score(arr[:4],arr[4])))
    return extra


def summarize(name,vals):
    rec=dict(remove=name,trials=len(vals))
    for k in ("gain","tail_gain"):
        f=np.array([p[k] for p in vals])
        rec.update({k+"_min":min(f),k+"_max":max(f),k+"_positive":int(sum(f>TOL))})
    return rec


def run(raw,out):
    controls()
    out.mkdir(exist_ok=True,parents=True)
    data,info,keys,coord,D,rank=prepared(raw)
    mask=admitted(data,10)
    ij=edges(rank,mask,10)
    ii,jj=ij
    assert mask.sum()==339 and len(ii)==1137
    for g,r in zip(data,info):
        r["eligible_colours"]=int(mask.sum())
        r["used_colours"]=len(set(ii)|set(jj))
        r["used_ids"]=len(set().union(*(set(g[i]) for i in set(ii)|set(jj))))
        r["used_rows"]=sum(len(x) for i in set(ii)|set(jj) for x in g[i].values())
    save(out,"samples",info)
    X=np.stack([distances(s,ij,10) for s in data[:4]])
    y=distances(data[-1],ij,10)
    main=score(X,y)
    print("primary",main,flush=True)
    save(out,"main",[main])
    preds,mu,L,benefit,second=compare(X,y)
    pair_stats=[dict(pair=key,mae=L[h].mean(),mean_predict=preds[h].mean(),
                     mse=(L[h]**2).mean()) for h,key in enumerate(NAMES)]
    save(out,"pairs",pair_stats)
    light=(coord[ii,0]+coord[jj,0])/2
    distance=D[ii,jj]
    summary=[]
    for x,name in [(distance,"distance"),(light,"lightness")]:
        groups=np.array_split(np.argsort(x,kind="stable"),4)
        for j,group in enumerate(groups):
            summary.append(dict(measure=name,quartile=j+1,lower_edge=min(x[group]),
                                upper_edge=max(x[group]),**score(X[:,group],y[group])))
    save(out,"bands",summary)
    # Public output contains distance summaries only. Stimulus IDs index colours.
    values=[]
    for j,(l,r) in enumerate(zip(ii,jj)):
        row=dict(chip_a=keys[l],chip_b=keys[r],distance=distance[j],lightness=light[j],
                 A=X[0,j],B=X[1,j],C=X[2,j],D=X[3,j],H=y[j],
                 gain=benefit[j],mse_gain=second[j])
        values.append(row)
    save(out,"edges",values)
    target=data[-1]
    ids=set().union(*(set(d) for d in target))
    complete=set.intersection(*(set(d) for d in target))
    assert len(ids)==55 and len(complete)==30
    subset=[{u:v for u,v in d.items() if u in complete} for d in target]
    alt=[dict(case="complete",**score(X,distances(subset,ij,10)))]
    alt.extend(alternatives(data,mask,rank,out))
    save(out,"sensitivity",alt)
    restricted=[]
    for u in sorted(ids):
        reduced=[{k:v for k,v in d.items() if k!=u} for d in target]
        restricted.append(score(X,distances(reduced,ij,10)))
    omissions=[summarize("one_H_ID",restricted)]
    deleted=[]
    for v in sorted(set(ii)|set(jj)):
        allowed=(ii!=v)&(jj!=v)
        deleted.append(score(X[:,allowed],y[allowed]))
    omissions.append(summarize("one_stimulus",deleted))
    save(out,"omissions",omissions)
    print("omissions",omissions,flush=True)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
