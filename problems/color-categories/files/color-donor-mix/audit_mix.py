"""Independent grouped enumeration with integer D10 and rational weights."""
from fractions import Fraction as F
from itertools import combinations,product
from math import lcm
from pathlib import Path
from statistics import mean
import csv
import sys

import numpy as np

BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/"color-donor-count"))
from expectation import load,integer_maps,save,PLACES


def audit(archive,lab,loc,out):
    data=load(archive,lab,loc)
    scale,z=integer_maps(archive,data)
    unit=2*scale*z.shape[1]
    with (out/"language.csv").open(encoding="utf-8",newline="") as stream:
        reference={int(row["language"]):row for row in csv.DictReader(stream)}
    quant=[50,75,90,95,99,100]
    result,tail,extreme=[],[],[]
    pairs_checked=0
    for target in PLACES:
        groups=[list(np.flatnonzero(data.areas==g)) for g in PLACES if g!=target]
        blocks=([list(combinations(g,2)) for g in groups],
                [list(product(g,h)) for g,h in combinations(groups,2)])
        for j in np.flatnonzero(data.areas==target):
            i,name=data.people[j][:2]
            item=[]
            for mode,strata in zip(["within","mixed"],blocks):
                # Each complete block has one third of the design probability.
                length=lcm(*map(len,strata))
                denom=length*len(strata)
                weighted=[]
                for group in strata:
                    a,b=np.array(group).T
                    costs=np.abs(z[a]+z[b]-2*z[j]).sum(axis=1)
                    weighted.extend((int(v),length//len(group),p) for v,p in zip(costs,group))
                pairs_checked+=len(weighted)
                assert sum(n for _,n,_ in weighted)==denom
                average=F(sum(n*v for v,n,_ in weighted),denom*unit)
                weighted.sort()
                cdf=0
                vals=[]
                for value,n,p in weighted:
                    cdf+=n
                    while len(vals)<len(quant) and 100*cdf>=quant[len(vals)]*denom:
                        vals.append(F(value,unit))
                assert cdf==denom
                # Average of exactly the worst 10 percent by probability mass.
                need=denom
                bad=0
                for v,n,_ in reversed(weighted):
                    use=min(need,10*n)
                    bad+=v*use
                    need-=use
                    if need==0:
                        break
                es=F(bad,denom*unit)
                for key,x in zip(("mae","q90","max"),[average,vals[2],vals[-1]]):
                    assert abs(x-F(reference[i][key+"_"+mode]))<F(1,10**12)
                x,y=weighted[-1][-1]
                extreme.append([i,name,target,mode,data.people[x][1],data.people[y][1],float(vals[-1])])
                item.append([average,*vals,es])
            result.append(item)
    print("integer costs",pairs_checked,"target counts",len(result))
    labels=["mean"]+["q"+str(q) for q in quant]+["worst_tenth_mean"]
    for j,key in enumerate(labels):
        a,b=([r[m][j] for r in result] for m in (0,1))
        na,nb=mean(a),mean(b)
        tail.append([key,float(na),float(nb),float(na-nb),sum(x>y for x,y in zip(a,b)),
                     sum(x==y for x,y in zip(a,b))])
        print(tail[-1])
    save(out,"tails","measure within mixed gain lower_with_mixing equal",tail)
    save(out,"maxima","language name area scheme donor_one donor_two maximum_mae",extreme)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
