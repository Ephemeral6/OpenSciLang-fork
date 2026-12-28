"""Matched differences, per-pair influence and independent error checks."""
from pathlib import Path
import sys
import shutil
import numpy as np
from scipy.integrate import cumulative_trapezoid
from setup_data import load,write,rows
from explicit import NAMES,COLS
from thermal import ll,probability,summaries
from direct import SELECT

DIFF=((0,1),(1,2),(0,2),(2,3),(2,4),(4,5),(2,5),(2,6),(6,7),
      (2,7),(5,7),(3,5),(3,7),(5,8),(7,9),(2,10))
ROOT=Path(__file__).resolve().parent.parent


def read(folder):
    with np.load(folder/"curve.npz",allow_pickle=False) as obj:
        count,density,power,start=obj["configuration"]
        val=obj["values"]
    assert val.shape==(count,75,len(NAMES),2*density+1)
    assert np.isfinite(val).all() and np.min(val)>=0
    for i,j in ((2,3),(4,5),(6,7),(2,4),(4,6),(5,7)):
        assert np.all(val[:,:,j]<=val[:,:,i]+1.e-12)
    return np.arange(-density,density+1)/density,val


def curve(raw,x,ids):
    l=ll(raw[...,np.asarray(ids)-1,:,:]).sum(axis=-3)
    p=probability(l,x)
    return p,summaries(p,x)


def fit(a,x,groups):
    means=a.mean(axis=0)
    full=probability(ll(means),x)
    ind=summaries(full,x)
    z=np.trapz(means,x,axis=-1)
    stats={}
    for key,ids in groups.items():
        p,v=curve(means,x,ids)
        parts,by=curve(a,x,ids)
        # Standard error by deleting one of the simultaneous randomized
        # batches per pair. Retain pairing across all model variants.
        _,leave=curve(np.maximum(0.,a.sum(axis=0)-a),x,ids)
        se=leave[:,:,0].std(axis=0)*np.sqrt(len(a)-1)
        stats[key]=(p,v,by[:,:,0],leave[:,:,0],se)
    return stats,full,ind,z


def batch_report(a,b,x,groups,out):
    main,curves,p,z=a
    low,_,small,_=b
    indiv=[]
    loss=[]
    for i in range(len(p)):
        for j,name in enumerate(NAMES):
            indiv.append([i+1,name,*p[i,j],small[i,j,0],p[i,j,0]-small[i,j,0]])
        for j,k in ((2,3),(4,5),(6,7)):
            loss.append([i+1,NAMES[j],1-z[i,k]/z[i,j],p[i,j,0],p[i,k,0],p[i,k,0]-p[i,j,0]])
    write(out/"single.csv","id method "+COLS+" base50 median_gap",indiv)
    write(out/"removed.csv","id method lost median bounded change",loss)
    combined=[]
    effects=[]
    posterior={}
    for key,ids in groups.items():
        g,v,by,leave,se=main[key]
        for i,name in enumerate(NAMES):
            combined.append([key,len(ids),name,*v[i],se[i],low[key][1][i,0],
                             v[i,0]-low[key][1][i,0],*by[:,i]])
            posterior[f"{key}_{name}"]=g[i]
        for j,k in DIFF:
            val=v[k,0]-v[j,0]
            other=low[key][1][k,0]-low[key][1][j,0]
            pair=leave[:,k]-leave[:,j]
            paired=pair.std()*np.sqrt(len(pair)-1)
            spread=by[:,k]-by[:,j]
            effects.append([key,NAMES[j],NAMES[k],val,paired,other,val-other,spread.min(),spread.max()])
    write(out/"joint.csv","group n method "+COLS+" se base50 median_gap "
          +" ".join(f"rep{k}" for k in range(len(by))),combined)
    write(out/"effects.csv","group old new difference paired_se base_difference grid_change "
          "batch_min batch_max",effects)
    write(out/"groups.csv","Gamma "+" ".join(posterior),
          ([u,*w] for u,w in zip(x,np.stack(list(posterior.values())).T)))
    # Selected full curves, plus common knots for checking the v5 product.
    write(out/"highlight.csv","Gamma "+" ".join(f"id{i}_{s}" for i in (3,59,72) for s in NAMES),
          ([u,*v] for u,v in zip(x,curves[[2,58,71]].reshape(-1,len(x)).T)))
    pick=(x>=-.075)&(x<=.26)
    names=[NAMES.index(s) for s in SELECT]
    v=curves[:,names,:][:,:,pick].reshape(-1,pick.sum()).T
    write(out/"densities.csv","Gamma "+" ".join(f"id{i}_{s}" for i in range(1,76) for s in SELECT),
          ([t,*row] for t,row in zip(x[pick],v)))
    check=rows(out/"densities.csv")
    for key,ids in groups.items():
        for s in SELECT:
            r=np.array([[float(row[f"id{i}_{s}"]) for row in check] for i in ids])
            u=probability(ll(r).sum(axis=0),x[pick])
            y=main[key][0][NAMES.index(s),pick]
            assert np.max(abs(u-y/np.trapz(y,x[pick])))<1.e-7
    print("max fine-base medians",max(abs(t[14]) for t in combined))
    print("paired differences, maximum grid change",max(abs(t[6]) for t in effects))
    influence=[]
    for key in ("v5","v5_34","common","st"):
        ids=groups[key]
        v=main[key][1]
        for j,k in ((2,3),(2,4),(4,5),(2,7)):
            a=ll(curves[np.array(ids)-1])
            for u,i in enumerate(ids):
                def median(base,alt,add):
                    log=a[:,base].sum(axis=0)-a[u,base]
                    if add:
                        log+=a[u,alt]
                    return summaries(probability(log,x),x)[0]
                influence.append([key,NAMES[j],NAMES[k],i,
                                  median(j,k,True)-v[j,0],v[k,0]-median(k,j,True),
                                  median(k,j,False)-median(j,k,False)])
    write(out/"influence.csv","group old new id first_change last_change difference_without_id",influence)


def comparisons(root,checks,out,x,main,groups):
    high,full,p,z=main
    direct=rows(checks/"direct.csv")
    stats=[]
    for i in range(75):
        for method in SELECT:
            k=NAMES.index(method)
            v=[a for a in direct if a["id"]==str(i+1) and a["method"]==method]
            assert len(v)==8
            y=np.array([float(r["median"]) for r in v])
            lost=np.array([float(r["lost"]) for r in v])
            a,b=(1-z[i,k+1]/z[i,k],lost.mean()) if method in SELECT[::2] else ("","")
            stats.append([i+1,method,p[i,k,0],y.mean(),y.std(ddof=1)/np.sqrt(len(y)),
                          p[i,k,0]-y.mean(),a,b])
    write(out/"direct_check.csv","id method grid50 mean_direct50 se_direct gap lost_grid lost_direct",stats)
    print("largest single gap",max(stats,key=lambda q:abs(q[5])))
    with np.load(checks/"point.npz",allow_pickle=False) as obj:
        knots=obj["axis"]
        points=obj["raw"]
    report=[]
    for key,ids in groups.items():
        q,m=curve(points.mean(axis=0),knots,ids)
        for j,name in enumerate(SELECT):
            y=high[key][0][NAMES.index(name)]
            f=np.interp(knots,x,y)
            cdf=cumulative_trapezoid(y,x,initial=0.)
            omitted=np.interp(knots[0],x,cdf)+1.-np.interp(knots[-1],x,cdf)
            f/=np.trapz(f,knots)
            val=summaries(f,knots)
            distance=np.max(abs(cumulative_trapezoid(f-q[j],knots,initial=0)))
            report.append([key,name,val[0],m[j,0],m[j,0]-val[0],distance,max(0.,omitted)])
    write(out/"point_check.csv","group method same_grid50 independent50 median_change max_cdf_gap omitted",report)
    print("largest alternative grid gap",max(report,key=lambda v:abs(v[4])))
    for name in ("input","direct","proposal","pointwise","support","width400","width600","width800","width_controls",
                 "pair72","depth72","components","moment","slow"):
        shutil.copyfile(checks/(name+".csv"),out/(name+".csv"))


def main(root,base,fine,checks,out):
    data,groups=load(root)
    out.mkdir(parents=True,exist_ok=True)
    x,a=read(fine)
    y,b=read(base)
    res=fit(a,x,groups)
    small=fit(b,y,groups)
    batch_report(res,small,x,groups,out)
    comparisons(root,checks,out,x,res,groups)
    for name in ("sensitivity.csv","refinement.csv"):
        shutil.copyfile(fine.parent/name,out/name)
    print("v5",res[0]["v5"][1][:,0])


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
