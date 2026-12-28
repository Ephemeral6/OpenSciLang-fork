"""Alternative proposal with explicit mass, plus acceleration classifications."""
from pathlib import Path
import sys
import numpy as np

from pilot32 import catalog,groups,curve,write,summaries,ll,LABELS,AU
from conditional import propose,pointwise
from posterior import generate,quantiles


def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    data=catalog(root)
    t=np.linspace(-.50,.60,1101)
    g=10.**(2*t)
    batches=8
    like=np.zeros((batches,len(data),len(t)))
    flags=[]
    checks=[]
    for i,r in enumerate(data):
        eq=[]
        for j in range(batches):
            p=propose(r,15,210+j)
            like[j,i]=pointwise(p,g)
            # This second integral eliminates Gamma by drawing F directly.
            z=generate(r,330+j,16,proposal="mixture")
            weights=z["weight"]
            acc=np.log10(r.vc**2/(r.s*AU))+2*np.log10(z["P"])
            b=z["mass_log"]
            eq.append(np.column_stack((z["gamma_log"],acc+b,acc,weights)))
        both=np.vstack(eq)
        G,k,k0,w=both.T
        q=quantiles(G,w)
        med=quantiles(k,w)
        cm=quantiles(k0,w)
        bc=np.stack([quantiles(v[:,0],v[:,-1]) for v in eq])
        flags.append([r.i,*q,bc[:,1].std(ddof=1)/np.sqrt(batches),
                      *med,*cm,np.average(k<-9,weights=w),np.average(k<-9.5,weights=w)])
        if (i+1)%4==0:
            print("independent",i+1,flush=True)
    mix=ll(like.mean(axis=0))
    grp=groups()
    for pos,tag in [(5,"mass"),(8,"fixed")]:
        for threshold in (-9.,-9.5):
            selected=tuple(row[0] for row in flags if row[pos+1]<threshold)
            print(tag,threshold,selected)
            name=f"new_{tag}"+("_strict" if threshold<-9 else "")
            grp[name]=selected
            if threshold==-9:
                grp[name+"_high"]=tuple(r.i for r in data if r.i not in selected)
    full={}
    for key,ids in grp.items():
        assert ids
        post=curve(mix,ids,t)
        val=summaries(post,t)
        extra=np.asarray([summaries(curve(ll(u),ids,t),t) for u in like])
        checks.append([key,len(ids),*val,extra[:,0].std(ddof=1)/np.sqrt(batches),
                       extra[:,0].min(),extra[:,0].max()])
        full[key]=post
        print(key,round(val[0],6),round(checks[-1][-3],8))
    write(out/"accelerations.csv","pilot q16 median q84 se logg16 logg50 logg84 "
          "nominal16 nominal50 nominal84 p_low p_very_low",flags)
    write(out/"verify.csv","group n "+LABELS+" se batch_min batch_max",checks)
    write(out/"verify_curves.csv","Gamma "+" ".join(full),
          ([v,*row] for v,row in zip(t,np.array(list(full.values())).T)))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
