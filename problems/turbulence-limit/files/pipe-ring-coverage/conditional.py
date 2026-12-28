"""Check whether the first ring is near other well-predicted rings or near strong signals."""
from pathlib import Path
import sys
import numpy as np
from lines import ORDER, SIZES, basis, save
from summarize import totals


def main(parts,cache,out):
    rows = []
    for c,n in zip(ORDER,SIZES):
        _,b,_ = basis(cache,c)
        with np.load(parts/(c+".npz"),allow_pickle=False) as f:
            v, q = f["v"][:,:4], f["q"][:,:,:4]
        r,_ = totals(v,q,b)
        P,T = r["full"],r["target"]
        e = P/T
        dist = np.minimum(np.arange(n), n-np.arange(n))/n
        ranks = np.argsort(abs(np.log(T/T[0])))
        masks = {"all":np.ones(n,bool), "omit_near_z":dist>=1/16, "strong":T>=T[0],
                 "within10pct":(T>=.9*T[0]) & (T<=1.1*T[0]),
                 "matched":np.isin(np.arange(n),ranks[:n//10])}
        masks["matched_far"] = masks["matched"] & masks["omit_near_z"]
        for tag,mask in masks.items():
            count = int(sum(mask))
            if count:
                rows.append(dict(case=c,selection=tag,number=count,
                                 equal_or_better=int(sum(e[mask]<=e[0])),
                                 fraction=np.mean(e[mask]<=e[0]),first_over_mean=T[0]/T.mean(),
                                 median=np.median(e[mask]),pooled=sum(P[mask])/sum(T[mask]),
                                 min_relative=T[mask].min()/T[0],max_relative=T[mask].max()/T[0]))
    save(out/"condition.csv",rows)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
