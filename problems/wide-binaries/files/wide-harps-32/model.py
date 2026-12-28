"""Compute the thermal likelihood on a common log-gravity grid."""
from pathlib import Path
from time import perf_counter
import argparse
import numpy as np

from pilot32 import catalog,groups,curve,write,summaries,ll,probability,LABELS,contrast
from thermal import one,nodes,scrambled,METHODS


def run(root,out,power,batches,start,grid):
    out.mkdir(parents=True,exist_ok=False)
    t,pad=nodes(grid)
    x=t[pad:-pad]
    systems=catalog(root)
    bins=groups()
    left=perf_counter()
    a=np.zeros((batches,len(systems),len(METHODS),len(x)))
    for i,s in enumerate(systems):
        for k in range(batches):
            u=scrambled((212101,s.i,k+start),power)
            a[k,i]=one(s,t,pad,u)
        if i%4==3:
            print(i+1,"of 32",round(perf_counter()-left,2),flush=True)
    like=ll(a.mean(axis=0))
    indiv=probability(like,x)
    single=summaries(indiv,x)
    write(out/"single.csv","id method "+LABELS,
          ([i+1,tag,*single[i,m]] for i in range(32) for m,tag in enumerate(METHODS)))
    write(out/"systems.csv","id separation_au d_pc total_mass vc_ms vx vy vz sx sy sz ux uy depth_s sigma_s",
          ([s.i,s.s,s.d,s.mass,s.vc,*s.y,*s.sigma,*s.sky,s.ell,s.width] for s in systems))
    write(out/"marginals.csv","Gamma "+" ".join(f"id{s.i}" for s in systems),
          ([val,*q] for val,q in zip(x,indiv[:,0].T)))
    rec=[]
    reps=[]
    full={}
    for key,ids in bins.items():
        p=curve(like,ids,x)
        full[key]=p
        est=summaries(p,x)
        block=np.stack([summaries(curve(ll(u),ids,x),x)[:,0] for u in a])
        leave=np.stack([summaries(curve(ll(np.maximum(0.,a.sum(axis=0)-u)),ids,x),x)[:,0] for u in a])
        se=np.std(leave,axis=0)*np.sqrt(batches-1)
        for j,method in enumerate(METHODS):
            rec.append([key,len(ids),method,*est[j],se[j],block[:,j].min(),block[:,j].max()])
            reps.extend([key,method,k+start,block[k,j],leave[k,j]] for k in range(batches))
        print(key,np.round(est[0],7),"se",round(se[0],8),flush=True)
    for low in ("low","low_no24","very_low","low_no1","low_no1_24"):
        for j,method in enumerate(METHODS):
            val=contrast(full[low][j],full["high"][j],x)
            each=np.array([contrast(curve(ll(u[:,j]),bins[low],x),
                                    curve(ll(u[:,j]),bins["high"],x),x)[0] for u in a])
            rec.append([low+"_minus_high",len(bins[low])+len(bins["high"]),method,
                        *val,each.std(ddof=1)/np.sqrt(batches),each.min(),each.max()])
    write(out/"joint.csv","group n method "+LABELS+" se batch_min batch_max",rec)
    write(out/"nets.csv","group method index median delete_median",reps)
    write(out/"combined.csv","Gamma "+" ".join(full),
          ([value,*q] for value,q in zip(x,np.array(list(full.values()))[:,0].T)))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--batches",type=int,default=8)
    p.add_argument("--power",type=int,default=17)
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--grid",type=int,default=800)
    run(**vars(p.parse_args()))
