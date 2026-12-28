"""Simulate paired ensembles. Per-chain numeric summaries are saved on completion."""
import argparse
from time import perf_counter
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
import numpy as np
from paired import (N,STEP,BOX,IDS,MOVES,SHIFTS,seeds,problem,prepare,translated,
                    choices,run,forward,target)

ANGLES="kneg2 kneg1 k0 k1 k2 pos_acute pos_obtuse neg_acute neg_obtuse positive_sky "
ANGLES+="P_le_07 both_positive low_F low_P nonneg_low_F nonneg_low_P"
METRICS=("acceptance sector_switches valid_extra changed_extra "
         "q16 median q84 mean p0 p02 p10 columns largest_column distinct0 "+ANGLES)
BLOCK=20000


def report(g,st,angles,moves,n):
    size=g.size
    yes=g>=0
    cnt=yes.sum(axis=0)
    total=angles.sum(axis=0)
    assert total[:5].sum()==size and total[5:9].sum()==size
    return np.r_[st[:,0].sum()/n,st[:,1:].sum(),moves.sum(axis=0),np.quantile(g,[.16,.50,.84]),
                 g.mean(),yes.mean(),(g>=.02).mean(),(g>=.1).mean(),
                 (cnt>0).sum(),cnt.max(),len(np.unique(g[yes])),total/size]


def worker(data,starts,dest,i,k,move,shift,sweeps):
    r,grid,d=data
    center,origin=starts
    x=translated(origin,shift)
    label=f"{i:02d}_{k:02d}_{move}_{shift}"
    before=perf_counter()
    record=dest/(label+".npz")
    seed,walkers,uniform,flip,offers=choices(r,i,k,sweeps)
    initial_gap=max(abs(target(t,d)-target(s,d)) for t,s in zip(x,origin))
    assert initial_gap<1e-6
    _,q,stats,changes,angles,moves=run(x,d,MOVES.index(move),BLOCK,seed,
                                      walkers,uniform,flip,offers)
    assert np.isfinite(q).all() and (abs(q)<1).all()
    assert changes.sum()==stats[:,1:].sum()
    nb=len(stats)
    last=slice(nb//2,None)
    g=q[len(q)//2:]
    result=report(g,stats[last],angles[last],moves[last],N*sweeps//2)
    assert len(result)==len(METRICS.split())
    counts=np.bincount(np.floor((g.ravel()+1)/STEP).astype(int),minlength=BOX)
    assert len(counts)==BOX and counts.sum()==N*sweeps//40
    # Blocks summarize both the discarded and retained halves.
    series=[]
    for j in range(nb):
        v=q[j*BLOCK//20:(j+1)*BLOCK//20]
        u=slice(j,j+1)
        series.append(report(v,stats[u],angles[u],moves[u],N*BLOCK))
    np.savez(record,params=np.array([i,k,MOVES.index(move),SHIFTS.index(shift),sweeps]),
             seed=seeds(i,k),base=center,gap=initial_gap,result=result,hist=counts,
             blocks=np.array(series))
    return label,*np.round(result[[0,5,8,9,11]],6),round(perf_counter()-before,2)


def main(root,out,ids,workers,reps,offset,sweeps,moves,shifts):
    assert sweeps%(2*BLOCK)==0
    out.mkdir(parents=True,exist_ok=False)
    data={i:problem(root,i) for i in ids}
    # Reuse the same pilot end and restart distribution for all comparisons.
    starts={(i,k):prepare(data[i],i,k) for k in range(offset,offset+reps) for i in ids}
    for (i,k),(m,x) in starts.items():
        print("pilot",i,k,np.round(m,6),flush=True)
    jobs=[(data[i],starts[i,k],out,i,k,move,shift,sweeps)
          for k in range(offset,offset+reps) for move in moves for i in ids for shift in shifts]
    start=perf_counter()
    print(1,len(jobs),*worker(*jobs[0]),flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        tasks=[pool.submit(worker,*args) for args in jobs[1:]]
        for n,job in enumerate(as_completed(tasks),2):
            print(n,len(jobs),*job.result(),"elapsed",round(perf_counter()-start,1),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--ids",type=int,nargs="+",default=IDS,choices=IDS)
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--reps",type=int,default=8)
    p.add_argument("--offset",type=int,default=0)
    p.add_argument("--sweeps",type=int,default=400000)
    p.add_argument("--moves",nargs="+",default=MOVES,choices=MOVES)
    p.add_argument("--shifts",nargs="+",default=SHIFTS,choices=SHIFTS)
    main(**vars(p.parse_args()))
