"""Independent scrambled batches for the common gravity scale.
Run from this directory with a new output directory. Optional --cache is
for local diagnostics and is unnecessary to reproduce the summaries.
"""
import argparse
from pathlib import Path
from time import perf_counter
import numpy as np

from density import (GRID,CENTERS,CASES,Grid,batch,seeds,stats,catalog,posterior,
                     log_curves)
from latent import save

COLUMNS="q025 q16 median q84 q975 prob_below_one outside_02_5"
WIDTH=.04
WIDTHS=[WIDTH,WIDTH/2,WIDTH*1.75]


def jackknife(x):
    return np.std(x,axis=0)*np.sqrt(len(x)-1)


def compute(data,grid,power,count,out,variants=CASES,widths=WIDTHS,start=0,cache=False,
            settings=lambda r:{}):
    assert count>=2 and widths[0]>0
    # Within each system, pool unnormalized importance masses before multiplying.
    # A batch index represents independently randomized nets at all systems.
    tic=perf_counter()
    n=len(variants)
    shape=(n,len(GRID),grid.h)
    ll=np.zeros((len(widths),*shape))
    deleted=np.zeros((count,*shape))
    each=np.zeros((count,*shape))
    singles=[]
    for j,r in enumerate(data):
        h=[]
        for q in range(start,start+count):
            h.append(batch(r,grid,power,seeds(q,r.i),variants,**settings(r)))
        total=np.sum(h,axis=0)
        for k,width in enumerate(widths):
            val=log_curves(total/count,width)
            ll[k]+=val
            if k==0:
                singles.append(val)
        for k,z in enumerate(h):
            each[k]+=log_curves(z,widths[0])
            deleted[k]+=log_curves(np.maximum(total-z,0)/(count-1),widths[0])
        if (j+1)%4==0 or j==0:
            print(j+1,"of",len(data),"elapsed",round(perf_counter()-tic,2),flush=True)
    full,hyper=posterior(ll[0],grid,True)
    main=stats(full)
    errors=np.stack([stats(posterior(t,grid)) for t in deleted])
    se=jackknife(errors)
    single=np.stack([stats(posterior(t,grid)) for t in each])
    alt=np.stack([stats(posterior(t,grid)) for t in ll])
    leave=np.stack([stats(posterior(ll[0]-x,grid)) for x in singles])
    if cache:
        np.savez(out/"local.npz",log_likelihood=np.array(singles),
                 deleted=errors,single=single,centers=GRID)
    for name,q,e,med in zip(variants,main,se,single[:,:,2].T):
        print(name,*(round(x,6) for x in q),"median se",round(e[2],5),
              "batch range",round(med.min(),4),round(med.max(),4),flush=True)
    save(out,"summary","case "+COLUMNS+" se16 se50 se84 batch_min batch_max halves_delta",
         ([label,*v,*err[1:4],ind.min(),ind.max(),small[2]-v[2]]
          for label,v,err,ind,small in zip(variants,main,se,single[:,:,2].T,alt[1])))
    save(out,"densities","log_gamma gamma "+" ".join(variants),
         ([x,np.exp(x),*row] for x,row in zip(GRID,full.T)))
    save(out,"batches","case batch seed_offset "+COLUMNS+" delete_median",
         ([label,k,start+k,*single[k,i],errors[k,i,2]] for i,label in enumerate(variants)
          for k in range(count)))
    save(out,"widths","case log_bandwidth "+COLUMNS,
         ([label,width,*alt[k,i]] for i,label in enumerate(variants) for k,width in enumerate(widths)))
    save(out,"omissions","case omitted "+COLUMNS,
         ([label,r.i,*leave[k,i]] for i,label in enumerate(variants) for k,r in enumerate(data)))
    save(out,"nuisance","case alpha_mean pm_jitter_mean rv_jitter_mean prior_pm_max_node_mass "
         "posterior_pm_max_node_mass",
         ([label,1.2+.2*(mass.sum(axis=(1,2)) @ grid.z),mass.sum(axis=(0,2)) @ grid.pm,
           mass.sum(axis=(0,1)) @ grid.rv,grid.zj[-1],mass[:,-1,:].sum()]
          for label,mass in zip(variants,hyper)))
    save(out,"shifts","first second difference median_ratio difference_se",
         ([u,v,main[j,2]-main[i,2],main[j,2]/main[i,2],
           jackknife(errors[:,j,2]-errors[:,i,2])]
          for i,u in enumerate(variants) for j,v in enumerate(variants) if j!=i))
    return full


def run():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("--power",type=int,default=17)
    parser.add_argument("--count",type=int,default=8)
    parser.add_argument("--grid",nargs=3,type=int,default=[3,6,2])
    parser.add_argument("--start",type=int,default=0)
    parser.add_argument("--cache",action="store_true")
    parser.add_argument("--mass-mode",action="store_true")
    parser.add_argument("--cases",nargs="+",choices=CASES,default=CASES)
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    if args.mass_mode:
        from density import STEP
        widths=[np.sqrt(.05**2/2-STEP**2/6),.05/np.sqrt(2),.05]
    else:
        widths=WIDTHS
    compute(catalog(args.input),Grid(*args.grid),args.power,args.count,args.out,args.cases,
            widths=widths,start=args.start,cache=args.cache,settings=lambda r:{"marginal_mass":args.mass_mode})


if __name__=="__main__":
    run()
