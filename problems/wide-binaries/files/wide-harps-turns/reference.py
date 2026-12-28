"""Conditional laws predicted by angular multiplicity, independent of the chains."""
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import cumulative_trapezoid
from paired import BASE,IDS,STEP,BOX,problem,write,rows
from states import turns,sample
from posterior import quantiles

AXIS=np.linspace(-1.,1.,BOX+1)
PARENT=BASE/"wide-harps-32"


def predictions(root,i):
    r,grid,d=problem(root,i)
    # On negative-depth, positive-sky, negative-inclination sectors,
    # canonical positive angles give turn 1 or 2. For turn 2 set B=1.
    power=18
    counts={k:[] for k in ("sector",2,1,0,-1)}
    by_batch=[]
    mass=[]
    for j in range(8):
        y=sample(r,100+j,power)
        y=y[y[:,16]>0]
        assert y.shape[1]==19
        w=y[:,14]
        g=y[:,5]
        k=turns(r,y[:,:6])[0]
        B=((y[:,9]<0)&(y[:,11]<0)).astype(int)
        np.testing.assert_array_equal(k,1+B)
        mass.append([i,100+j,len(w),w.sum(),w @ B,(w @ B)/w.sum()])
        factors={2:B,1:1+B,0:2-B,-1:1-B}
        np.testing.assert_array_equal(sum(factors.values()),np.full(len(w),4))
        for label,f in {"sector":np.ones(len(w)),**factors}.items():
            if label!="sector":
                direct=np.sum([(k-code==label).astype(int) for code in (0,1,1,2)],axis=0)
                np.testing.assert_array_equal(f,direct)
            wt=f*w/(1 if label=="sector" else 4)
            counts[label].append(np.column_stack((g,wt)))
            if wt.sum()==0:
                continue
            by_batch.append([i,label,100+j,wt.sum()/w.sum(),*quantiles(g,wt),
                             *[wt[g>=t].sum()/wt.sum() for t in (0,.02,.10)]])
    curves={}
    stats=[]
    denominator=sum(t[:,1].sum() for t in counts["sector"])
    for key,parts in counts.items():
        g,w=np.concatenate(parts).T
        if w.sum()==0:
            stats.append([i,key,0,*[""]*7])
            continue
        p=np.histogram(g,bins=AXIS,weights=w)[0]
        c=np.r_[0.,p.cumsum()/p.sum()]
        curves[key]=c
        data=[x[5] for x in by_batch if x[1]==key]
        se=np.std(data,ddof=1)/np.sqrt(len(data))
        stats.append([i,key,w.sum()/denominator,*quantiles(g,w),
                      *[w[g>=t].sum()/w.sum() for t in (0,.02,.10)],se])
    print("pilot",i,stats,flush=True)
    return stats,by_batch,mass,curves


def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    cdfs={}
    results=[]
    reps=[]
    fraction=[]
    truth=rows(PARENT/"marginals.csv")
    t=np.array([float(u["Gamma"]) for u in truth])
    ref=rows(PARENT/"per_pair.csv")
    for i in IDS:
        p=np.array([float(v[f"id{i}"]) for v in truth])
        q=cumulative_trapezoid(p,t,initial=0.)
        c=np.interp(AXIS,t,q/q[-1])
        assert abs(float(ref[i-1]["model50"])-np.interp(.50,c,AXIS))<.00002
        cdfs[f"id{i}_full"]=c
        if i==1:
            continue
        a,b,m,curves=predictions(root,i)
        results.extend(a)
        reps.extend(b)
        fraction.extend(m)
        for label,x in curves.items():
            cdfs[f"id{i}_{label}"]=x
    write(out/"laws.csv","pilot turn mass q16 median q84 p0 p02 p10 median_se",results)
    write(out/"batches.csv","pilot turn batch mass q16 median q84 p0 p02 p10",reps)
    write(out/"fraction.csv","pilot batch physical_draws weight weight_B fraction_B",fraction)
    write(out/"expected.csv","Gamma "+" ".join(cdfs),
          ([g,*v] for g,v in zip(AXIS,np.array(list(cdfs.values())).T)))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
