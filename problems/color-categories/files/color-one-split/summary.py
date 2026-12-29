"""Aggregate paired-split results. Rational comparisons for reported cutoffs."""
from pathlib import Path
from fractions import Fraction as F
import sys
import csv
from statistics import mean,median
from paired import save,original


def run(edge,ring,out):
    with (out/"splits.csv").open(encoding="utf-8") as file:
        data=list(csv.DictReader(file))
    e=original(edge,"id")
    u=original(ring,"code")
    assert len(data)==79 and set(int(t["id"]) for t in data)==set(e)==set(u)
    exact=[x for x in data if int(x["exact"])]
    rows=[]
    sets=[("all",data),("enumerated",exact)]
    sets.extend((signs,[x for x in data if x["mean_signs"]==signs])
                for signs in ["++","+-","-+","--"])
    sets.extend((g,[x for x in data if x["area"]==g]) for g in ["AF","AP","NC","SA"])
    for label,subset in sets:
        def values(k):
            return [float(r[k]) for r in subset]
        def avg(k):
            return mean(values(k))
        p=values("p_both")
        lo=values("lower")
        hi=values("upper")
        line=dict(group=label,count=len(subset),edge=avg("p_edge"),ring=avg("p_ring"),
                  product=avg("product"),joint=mean(p),lower=mean(lo),upper=mean(hi),
                  median=median(p),minimum=min(p),maximum=max(p),
                  excess=avg("excess"),excess_low=avg("excess_low"),excess_high=avg("excess_high"),
                  pos=sum(t>0 for t in values("excess_low")),neg=sum(t<0 for t in values("excess_high")))
        for f in (50,75):
            line["above_"+str(f)]=sum(t>f/100 for t in p)
            line["low_count_"+str(f)]=sum(t>f/100 for t in lo)
            line["high_count_"+str(f)]=sum(t>f/100 for t in hi)
            line["below_"+str(f)]=sum(t<f/100 for t in hi)
        rows.append(line)
    save(out,"summary",rows)
    print(rows[0])
    cuts=[]
    for t in map(F,["0","1/2","1","2","5","10"]):
        def good(d):
            return {k for k,r in d.items()
                    if 100*(F(r["base"])-F(r["plus"]))>t*F(r["base"])}
        a,b=good(e),good(u)
        cuts.append(dict(percent=str(t),edge=len(a),ring=len(b),both=len(a&b)))
    save(out,"thresholds",cuts)
    print("thresholds",cuts)
    assert cuts[0]["both"]==57
    # Equally likely outcomes of two tasks. Both expected gains positive,
    # neither draw gives a joint improvement. Losses are nonnegative.
    gains=[(2,-1),(-1,2)]
    assert all(mean(x)>0 for x in zip(*gains))
    assert sum(min(x)>0 for x in gains)==0


if __name__=="__main__":
    run(*[Path(t) for t in sys.argv[1:4]])
