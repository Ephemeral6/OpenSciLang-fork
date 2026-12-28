"""Independent randomized integrations, pooled before multiplying systems."""
from pathlib import Path
from time import perf_counter
import argparse
import numpy as np
from scipy.integrate import cumulative_trapezoid

from orbit_data import inputs,ARCH,OTHER,write
from thermal import one,nodes,aggregate,summaries,scrambled,ll,METHODS,probability

LABELS="median lower_half upper_half q16 q84 q025 q975 prob_below_zero gamma50"


def sample(root,grid,pad,filename,start,batches,power):
    data,g=inputs(root,filename)
    a=np.empty((batches,len(data),len(METHODS),len(grid)-2*pad))
    tic=perf_counter()
    for i,r in enumerate(data):
        for k in range(batches):
            u=scrambled((1800,r.i,start+k),power)
            a[k,i]=one(r,grid,pad,u)
        if i%10==0 or i==74:
            print(i+1,"of 75",round(perf_counter()-tic,3),"s",flush=True)
    return data,g,a


def process(dest,data,groups,a,x,start,cache):
    if cache:
        np.savez(dest/"local.npz",batches=a,x=x)
    # At fixed Gamma, systems have independent latent variables.
    pooled=a.mean(axis=0)
    loglike=ll(pooled)
    indiv=probability(loglike,x)
    q=summaries(indiv,x)
    write(dest/"local_summary.csv","id model "+LABELS,
          ([t.i,key,*q[i,j]] for i,t in enumerate(data) for j,key in enumerate(METHODS)))
    write(dest/"components.csv","id d_pc s_au total_mass vc_ms west_ms north_ms approach_ms "
          "west_err north_err approach_err west_direction north_direction depth_s depth_sigma_s",
          ([t.i,t.d,t.s,t.mass,t.vc,*t.y,*t.sigma,*t.sky,t.ell,t.width] for t in data))
    grouped=[]
    scrambled_rows=[]
    differences=[]
    leave=[]
    curves=[]
    b=len(a)
    for k,ids in groups.items():
        p=aggregate(loglike,x,ids)
        val=summaries(p,x)
        print(k,"main",np.round(val[0],7),"medians",np.round(val[:,0],7),flush=True)
        raw=np.array([summaries(aggregate(ll(u),x,ids),x)[:,0] for u in a])
        jack=np.array([summaries(aggregate(ll(np.maximum(0.,pooled*b-u)/(b-1)),x,ids),x)[:,0]
                       for u in a])
        for j,method in enumerate(METHODS):
            grouped.append([k,len(ids),method,*val[j],jack[:,j].std()*np.sqrt(b-1),
                            raw[:,j].min(),raw[:,j].max()])
            for i in range(b):
                scrambled_rows.append([k,method,start+i,raw[i,j],jack[i,j]])
        curves.append(p)
        if k in ("st","v5","v2","common"):
            for i in ids:
                other=aggregate(loglike[:,0],x,[z for z in ids if z!=i])
                d=summaries(other,x)
                leave.append([k,i,*d,d[0]-val[0,0]])
    for ia,k in enumerate(groups):
        for ib,key in enumerate(groups):
            if ib<=ia:
                continue
            c,d=curves[ia],curves[ib]
            sup=np.max(abs(cumulative_trapezoid(c-d,x,axis=1)),axis=1)
            for j,label in enumerate(METHODS):
                base=summaries(c[j],x)
                later=summaries(d[j],x)
                differences.append([k,key,label,later[0]-base[0],later[-1]/base[-1],sup[j]])
    write(dest/"joint.csv","selection n model "+LABELS+" se batch_min batch_max",grouped)
    write(dest/"batch.csv","selection model index median delete_median",scrambled_rows)
    write(dest/"delete.csv","selection omitted "+LABELS+" change",leave)
    write(dest/"density.csv","Gamma "+" ".join(groups),([t,*m] for t,m in zip(x,np.array(curves)[:,0].T)))
    write(dest/"difference.csv","first second model delta_median gamma_ratio cdf_gap",differences)
    # Save only the individual baseline PDFs for independent product checks.
    write(dest/"individual.csv","Gamma "+" ".join(f"id{r.i}" for r in data),
          ([t,*m] for t,m in zip(x,indiv[:,0].T)))


def run():
    p=argparse.ArgumentParser()
    p.add_argument("input",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--grid",type=int,default=400)
    p.add_argument("--start",type=int,default=0)
    p.add_argument("--batches",type=int,default=8)
    p.add_argument("--power",type=int,default=16)
    p.add_argument("--other",action="store_true")
    p.add_argument("--cache",action="store_true")
    a=p.parse_args()
    assert a.batches>=2 and a.grid>=100
    a.out.mkdir(parents=True,exist_ok=False)
    t,h=nodes(a.grid)
    data,groups,s=sample(a.input,t,h,OTHER if a.other else ARCH,a.start,a.batches,a.power)
    process(a.out,data,groups,s,t[h:-h],a.start,a.cache)


if __name__=="__main__":
    run()
