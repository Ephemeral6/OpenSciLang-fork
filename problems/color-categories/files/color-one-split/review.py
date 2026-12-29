"""Counts and exact probability comparisons conditional on numerical gain signs."""
from fractions import Fraction as F
from pathlib import Path
import csv
import sys
from statistics import mean,median
from paired import save


def run(out):
    with (out/"census.csv").open(encoding="utf8") as f:
        data=list(csv.DictReader(f))
    assert len(data)==len(set(r["id"] for r in data))==79
    results=[]
    for key in ["all","++","+-","-+","--","AF","AP","NC","SA"]:
        part=[r for r in data if key in ("all",r["area"],r["mean_signs"])]
        def ratios(k,t="splits"):
            return [F(int(z[k]),int(z[t])) for z in part]
        e,u,p=map(ratios,["edge","ring","both"])
        separate=[x*y for x,y in zip(e,u)]
        diff=[a-b for a,b in zip(p,separate)]
        few=[F(int(t["both"])-int(t["near_edge"])-int(t["near_ring"]),int(t["splits"])) for t in part]
        many=[F(int(t["both"])+int(t["near_edge"])+int(t["near_ring"]),int(t["splits"])) for t in part]
        for cutoff in (F(1,2),F(3,4)):
            assert all((lo>cutoff)==(hi>cutoff) for lo,hi in zip(few,many))
        line=dict(group=key,languages=len(part),p_edge=float(mean(e)),p_ring=float(mean(u)),
                  p_joint=float(mean(p)),median=float(median(p)),minimum=float(min(p)),maximum=float(max(p)),
                  independent=float(mean(separate)),excess=float(mean(diff)),
                  greater=sum(d>0 for d in diff),equal=sum(d==0 for d in diff),less=sum(d<0 for d in diff),
                  above_half=sum(2*q>1 for q in p),above_three_quarters=sum(4*q>3 for q in p),
                  train_all=float(mean(ratios("train_all","training"))),
                  train_zero=float(mean(ratios("train_zero","training"))),
                  train_majority=float(mean(ratios("train_majority","training"))))
        results.append(line)
        print(key,len(part),line["above_half"],line["above_three_quarters"],round(line["p_joint"],6))
    save(out,"findings",results)
    print(results[0])


if __name__=="__main__":
    run(Path(sys.argv[1]))
