"""Aggregate numeric outputs and compare with full and angle-restricted references."""
from pathlib import Path
from collections import defaultdict
import argparse
import shutil
import numpy as np
from paired import (BASE,IDS,N,SHIFTS,MOVES,STEP,BOX,write,rows,seeds)
from simulate import METRICS,ANGLES,BLOCK
from reference import AXIS

SWEEPS=400000
KEY="pilot rep move translation"
LABELS=METRICS.split()


def fields(a):
    assert len(a)==len(LABELS) and np.isfinite(a).all()
    return dict(zip(LABELS,a))


def verify(hist,size,values):
    assert hist.shape==(BOX,) and np.issubdtype(hist.dtype,np.integer)
    assert hist.min()>=0 and hist.sum()==size
    for name,k in (("p0",1000),("p02",1020),("p10",1100)):
        assert abs(hist[k:].sum()/size-values[name])<1.e-10
    c=np.cumsum(hist)/size
    for name,cut in (("q16",.16),("median",.5),("q84",.84)):
        lo=np.searchsorted(c,cut,side="left")
        hi=np.searchsorted(c,cut,side="right")+1
        assert AXIS[lo]-1.e-10<=values[name]<=AXIS[hi]+1.e-10
    return np.r_[0.,c]


def named(i,k,move,shift):
    return f"{i:02d}_{k:02d}_{move}_{shift}"


def expected(tests):
    data=rows(tests/"expected.csv")
    x=np.array([float(v["Gamma"]) for v in data])
    np.testing.assert_allclose(AXIS,x,atol=1e-13,rtol=0)
    truth={k:np.array([float(v[k]) for v in data]) for k in data[0] if k!="Gamma"}
    for p in truth.values():
        assert p[-1]>.999999 and p[0]<1e-8 and np.min(np.diff(p))>-1e-8
    return truth


def diagnose(i,shift,c,truth):
    def diff(key):
        return np.max(abs(c-truth[f"id{i}_{key}"]))
    offset=int(shift in ("omega","both"))+int(shift in ("nu","both"))
    if i==1:
        return [diff("full"),"","",""]
    k=(2 if i==17 else 1)-offset
    return [diff("full"),diff("sector"),k,diff(k)]


def readcases(main,tests,reps):
    starts={(int(r["pilot"]),int(r["rep"])):r for r in rows(tests/"starts.csv")}
    truth=expected(tests)
    allruns=[]
    timeline=[]
    counts={}
    for i in IDS:
        for k in range(reps):
            for move in MOVES:
                for shift in SHIFTS:
                    tag=named(i,k,move,shift)
                    with np.load(main/(tag+".npz"),allow_pickle=False) as a:
                        params=[i,k,MOVES.index(move),SHIFTS.index(shift),SWEEPS]
                        np.testing.assert_array_equal(a["params"],params)
                        np.testing.assert_array_equal(a["seed"],seeds(i,k))
                        prev=starts[i,k]
                        u=[float(prev[key]) for key in "eccen inc omega nu b Gamma".split()]
                        np.testing.assert_allclose(a["base"],u,atol=1.e-8,rtol=0)
                        assert 0<=float(a["gap"])<1.e-6
                        y=fields(a["result"])
                        h=a["hist"]
                        c=verify(h,SWEEPS*N//40,y)
                        dx=diagnose(i,shift,c,truth)
                        rec=[i,k,move,shift]
                        allruns.append([*rec,*a["result"],float(a["gap"]),*dx])
                        counts[tag]=h
                        blocks=a["blocks"]
                        assert len(blocks)==SWEEPS//BLOCK
                        for j,row in enumerate(blocks):
                            timeline.append([*rec,(j+1)*BLOCK,int(j>=len(blocks)//2),*row])
                        for key in ["acceptance","mean","p0","p02","p10",*ANGLES.split()]:
                            assert abs(y[key]-blocks[len(blocks)//2:,LABELS.index(key)].mean())<1.e-12
                        for key in ("sector_switches","changed_extra","valid_extra"):
                            assert y[key]==blocks[len(blocks)//2:,LABELS.index(key)].sum()
    assert len(allruns)==len(counts)==36*reps
    return allruns,timeline,counts


def compact(cases,counts):
    groups=defaultdict(list)
    paired=defaultdict(list)
    for row in cases:
        i,k,move,shift=row[:4]
        a=fields(row[4:4+len(LABELS)])
        a["cdf_full"]=row[-4]
        if i!=1:
            a["cdf_sector"]=row[-3]
            a["cdf_turn"]=row[-1]
        groups[i,move,shift].append(a)
        paired[i,k,move].append(a)
    across=[]
    for key,u in groups.items():
        for col in u[0]:
            a=np.array([v[col] for v in u])
            across.append([*key,col,len(a),a.min(),np.median(a),a.max(),a.mean(),np.count_nonzero(a==0)])
    comparisons=[]
    for (i,k,move),data in paired.items():
        assert len(data)==4
        med=np.array([v["median"] for v in data])
        p=np.array([v["p0"] for v in data])
        q=np.array([v["p02"] for v in data])
        raw=[counts[named(i,k,move,s)] for s in SHIFTS]
        stacked=np.stack([np.cumsum(h)/h.sum() for h in raw])
        span=(stacked.max(axis=0)-stacked.min(axis=0)).max()
        n=len(set(x.tobytes() for x in raw))
        comparisons.append([i,k,move,*med,*list(med[1:]-med[0]),np.ptp(med),np.ptp(p),np.ptp(q),span,n])
    return across,comparisons


def main(main,tests,out,reps):
    out.mkdir(parents=True,exist_ok=True)
    cases,timeline,counts=readcases(main,tests,reps)
    across,paired=compact(cases,counts)
    if reps==8:
        assert len(list(main.glob("*.npz")))==len(cases)
    for tag in ("batches","controls","expected","first","floating","fraction","laws","starts"):
        shutil.copyfile(tests/(tag+".csv"),out/(tag+".csv"))
    write(out/"runs.csv",KEY+" "+METRICS+" initial_gap cdf_full cdf_sector turn cdf_turn",cases)
    write(out/"blocks.csv",KEY+" sweep retained "+METRICS,timeline)
    write(out/"hist.csv","left "+" ".join(counts),
          ([a,*h] for a,h in zip(AXIS[:-1],np.array(list(counts.values())).T)))
    write(out/"summary.csv","pilot move translation metric reps min median max mean zeros",across)
    write(out/"pairs.csv","pilot rep move median_original median_omega median_nu median_both "
          "diff_omega diff_nu diff_both range_median range_p0 range_p02 range_cdf distinct_hist",paired)
    print("Checked",len(cases),"chains",len(timeline),"blocks",len(paired),"paired sets")
    for i in IDS:
        for method in MOVES:
            a=np.array([v[10:] for v in paired if v[0]==i and v[2]==method])
            print(i,method,"median ranges, p0,p02,cdf,distinct",np.round(np.median(a,axis=0),6))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("main",type=Path)
    p.add_argument("tests",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--reps",type=int,default=8)
    main(**vars(p.parse_args()))
