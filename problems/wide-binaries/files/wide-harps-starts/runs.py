"""Compare paired starting protocols at the same target and sampler settings."""
import argparse
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
from time import perf_counter
import numpy as np

from pilot import problem,dispersed,other_start,write,target
from stretch import sample

CONFIGS=("grid","dispersed","other")
STATS="acceptance sector_changes walkers_moving acute_fraction positive_obtuse negative_acute negative_obtuse "
STATS+="P_le_07 positive_sign log_density_mean q16 median q84"
NAMES="start replicate restart"
TAGS=("e","inc","omega","phase","b","Gamma")
PARAMS=" ".join(tag+"_"+v for tag in ("pilot_med","pilot_end","main_start") for v in TAGS)


def seeds(name,k):
    return [int(v) for v in np.random.SeedSequence([78123,CONFIGS.index(name),k]).generate_state(4)]


def initial(r,grid,name,seed,n):
    rng=np.random.default_rng(seed)
    if name=="dispersed":
        a=dispersed(r,rng,n)
    else:
        base=grid if name=="grid" else other_start(r)
        a=base+rng.normal(size=(n,6))*.01
    return np.ascontiguousarray(a)


def frac(incs):
    return np.mean((incs>0)&(incs<90))


def main_stats(gs,br,stats,moves,ext,total):
    n=br.size
    counts=stats.sum(axis=0)
    geometry=ext.sum(axis=0)
    assert geometry[3]==n and counts[1:].sum()==moves.sum()
    return [counts[0]/total,moves.sum(),np.count_nonzero(moves.sum(axis=0)),
            *[np.mean(br==j) for j in range(4)],*list(geometry[:3]/geometry[3]),
            *np.quantile(gs,[.16,.5,.84])]


def run_case(data,name,k,sweeps,n=200,block=10000):
    r,grid,d=data
    t=perf_counter()
    a,b,c,e=seeds(name,k)
    start=initial(r,grid,name,a,n)
    end,pilot,pclass,pstats,pmoves,_=sample(start,d,b,10000,5000,15,10000,True)
    center=np.median(pilot.reshape(-1,6),axis=0)
    new=center+np.random.default_rng(c).normal(size=(n,6))*.001
    results=[]
    trajectory=[]
    flow=[]
    track=[]
    for restart in (1,0):
        x0=new if restart else end
        x0=np.ascontiguousarray(x0)
        y,g,br,ast,mov,ext=sample(x0,d,e,sweeps,0,20,block,False)
        skip=sweeps//2
        ib=skip//block
        discard=skip//20
        stats=main_stats(g[discard:,:,0],br[discard:],ast[ib:],mov[ib:],ext[ib:],skip*n)
        label=[name,k,restart]
        results.append([*label,*stats])
        pre=np.median([target(x,d) for x in x0])
        track.append([*label,a,b,c,e,frac(start[:,1]),np.mean(pclass==0),frac(end[:,1]),
                      frac(x0[:,1]),pre,*center,*np.median(end,axis=0),*np.median(x0,axis=0)])
        for j in range(sweeps//block):
            sel=slice(j*block//20,(j+1)*block//20)
            z=main_stats(g[sel,:,0],br[sel],ast[j:j+1],mov[j:j+1],ext[j:j+1],block*n)
            trajectory.append([*label,(j+1)*block,int(j>=ib),*z])
        for window,u in [("first",slice(0,ib)),("second",slice(ib,None))]:
            m=ast[u,1:].sum(axis=0).reshape(4,4)
            for i in range(4):
                flow.append([*label,window,i,*m[i]])
        print(name,k,"restart",restart,"acc, sector changes, walkers, acute, median",
              *(round(v,6) for v in [*stats[:4],stats[-2]]),"elapsed",round(perf_counter()-t,2),flush=True)
        del y,g,br,ast,mov,ext
    return results,trajectory,flow,track


def main(root,dest,rep,offset,workers,sweeps,configs):
    data=problem(root)
    assert sweeps%20000==0
    dest.mkdir(parents=True,exist_ok=False)
    headers=[("runs",NAMES+" "+STATS),("trajectory",NAMES+" sweep retained "+STATS),
             ("transitions",NAMES+" half origin to_pa to_po to_na to_no"),
             ("initial",NAMES+" initial_seed pilot_seed restart_seed main_seed initial_acute "
              "pilot_acute end_acute main_acute start_log_median "+PARAMS)]
    start=initial(data[0],data[1],"grid",23,200)
    sample(start,data[2],1314,20,0,20,20,False)
    jobs={}
    tic=perf_counter()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures={pool.submit(run_case,data,tag,k,sweeps):(tag,k)
                 for k in range(offset,offset+rep) for tag in configs}
        for future in as_completed(futures):
            key=futures[future]
            jobs[key]=future.result()
            for i,(name,header) in enumerate(headers):
                write(dest/(name+".csv"),header,(r for a in sorted(jobs) for r in jobs[a][i]))
            print(len(jobs),"of",len(futures),"elapsed",round(perf_counter()-tic,2),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("dest",type=Path)
    p.add_argument("--rep",type=int,default=8)
    p.add_argument("--offset",type=int,default=0)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--sweeps",type=int,default=400000)
    p.add_argument("--configs",nargs="+",choices=CONFIGS,default=CONFIGS)
    main(**vars(p.parse_args()))
