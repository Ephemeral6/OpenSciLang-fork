"""Join support-only controls, path checks, predicted mixtures and matched contrasts."""
from pathlib import Path
import sys
import argparse
import numpy as np
from collect import named,fields,verify,expected,SWEEPS
from joint import read_hist
from paired import IDS,MOVES,N,SHIFTS,rows,write,seeds
from reference import AXIS


def common(folder,out,hist,truth,db,reps):
    data=[]
    counts={}
    for k in range(reps):
        for i in IDS:
            if i==22 and k>0:
                continue
            orig=named(i,k,"stretch","original")
            for j,s in enumerate(SHIFTS):
                label=f"{i:02d}_{k:02d}_{s}"
                with np.load(folder/(label+".npz"),allow_pickle=False) as a:
                    np.testing.assert_array_equal(a["params"],[i,k,j])
                    assert a["seed"]==seeds(i,k)[3]
                    n=named(i,k,"stretch",s)
                    v=a["result"]
                    y=dict(zip(["acceptance","q16","median","q84","p0","p02","p10"],v))
                    h=a["hist"]
                    c=verify(h,N*SWEEPS//40,y)
                    dx=np.max(abs(c-truth[f"id{i}_full"]))
                    dev=np.max(abs(c-np.r_[0.,hist[n].cumsum()/hist[n].sum()]))
                    if j==0 or i==22:
                        np.testing.assert_array_equal(h,hist[orig])
                        assert abs(v[2]-float(db[orig]["median"]))<1.e-10
                        assert v[-1]==N*SWEEPS//40
                    data.append([i,k,s,*v,dx,dev,v[2]-float(db[n]["median"])])
                    counts[label]=h
    write(out/"common.csv","pilot rep translation acceptance q16 median q84 p0 p02 p10 "
          "pos_acute pos_obtuse neg_acute neg_obtuse identical_positions cdf_full cdf_native median_minus_native",data)
    write(out/"common_hist.csv","left "+" ".join(counts),
          ([x,*v] for x,v in zip(AXIS[:-1],np.array(list(counts.values())).T)))
    print("common-coordinate comparisons",len(data))


def admixture(out,hist,t,db,reps):
    # Within k=1 and the stated sector of pair 17, the two-positive-angle
    # fraction counts the non-B contribution. Vary that mixture only.
    ref=rows(out/"laws.csv")
    mass={r["turn"]:float(r["mass"]) for r in ref if r["pilot"]=="17"}
    prob=mass["-1"]/mass["1"]
    assert abs(mass["2"]*2+mass["-1"]-mass["1"])<1e-9
    c2=t["id17_2"]
    cm=t["id17_-1"]
    c1=t["id17_1"]
    np.testing.assert_allclose(c1,prob*cm+(1-prob)*c2,atol=5.e-10,rtol=0)
    a=[]
    for k in range(reps):
        for s in ("omega","nu"):
            key=named(17,k,"stretch",s)
            v=db[key]
            own=float(v["both_positive"])
            c=np.r_[0.,np.cumsum(hist[key])/hist[key].sum()]
            mix=own*cm+(1-own)*c2
            a.append([k,s,prob,own,float(v["k1"]),float(v["neg_acute"]),float(v["positive_sky"]),
                      float(v["median"]),np.interp(.5,c1,AXIS),np.interp(.5,mix,AXIS),
                      np.max(abs(c-c1)),np.max(abs(c-mix))])
    write(out/"mixture.csv","rep translation target_positive actual_positive fraction_k1 "
          "fraction_neg_acute fraction_sky_plus actual_median predicted_median mixture_median "
          "gap_before gap_after",a)
    print("median CDF gaps for k=1",np.median([r[-2:] for r in a],axis=0))


def summarize(out,db,reps):
    summary=[]
    for i in IDS:
        for method in MOVES:
            group=[db[named(i,k,method,s)] for k in range(reps) for s in SHIFTS]
            for label in ("median","p0","p02","p10","cdf_full","cdf_sector","cdf_turn",
                          "columns","acceptance","pos_acute","neg_acute","neg_obtuse",
                          "positive_sky","sector_switches","changed_extra"):
                vals=[float(a[label]) for a in group if a[label]]
                if not vals:
                    continue
                summary.append([i,method,label,len(vals),np.min(vals),np.median(vals),np.max(vals),
                                np.mean(vals),sum(q==0 for q in vals)])
    write(out/"ranges.csv","pilot move metric n min median max mean zero_count",summary)
    for r in summary:
        if r[2]=="cdf_full":
            print(r[0],r[1],"full CDF gap",np.round(r[4:7],6))


def main(folder,out,reps):
    db={named(int(r["pilot"]),int(r["rep"]),r["move"],r["translation"]):r for r in rows(out/"runs.csv")}
    x,hist,_=read_hist(out)
    t=expected(out)
    summarize(out,db,reps)
    admixture(out,hist,t,db,reps)
    common(folder,out,hist,t,db,reps)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("folder",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--reps",type=int,default=8)
    main(**vars(p.parse_args()))
