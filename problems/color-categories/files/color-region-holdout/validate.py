"""Independent edge construction, subsample dynamic program and least-squares check."""
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import combinations,permutations
from math import comb,hypot
from pathlib import Path
import csv
import sys

import numpy as np

from dataset import load
from models import route
from rebuild import de00
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-four-chip-cycle"))
from verify import load as read_charts

# Independent region coding of the recording locations, in archive order.
IDS = {
    "AF":[1,14,28,33,35,36,43,56,61,62,73,75,77,100,104,105],
    "AP":[2,3,6,8,11,12,13,15,24,44,47,48,49,51,52,54,55,57,58,60,63,64,65,69,76,81,83,89,90,94,97,101,103,106],
    "NC":[4,7,16,17,26,31,38,41,42,45,46,50,59,67,68,70,71,72,78,80,82,85,88,92,93,95,98,109,110],
    "SA":[5,9,10,18,19,20,21,22,23,25,27,29,30,32,34,37,39,40,53,66,74,79,84,86,87,91,96,99,102,107,108]
}


@lru_cache(None)
def imbalance(up,down,m):
    distribution=[Counter() for _ in range(11)]
    distribution[0][0]=1
    for step in [1]*up+[-1]*down+[0]*(m-up-down):
        for h in range(10,0,-1):
            for d,n in distribution[h-1].items():
                distribution[h][d+step]+=n
    assert sum(distribution[10].values())==comb(m,10)
    return sum(abs(d)*n for d,n in distribution[10].items())


def outcomes(left,right):
    m=len(left)
    common=sum((Counter(left)&Counter(right)).values())
    total=0
    for t in set(left)|set(right):
        k=sum(u==v==t for u,v in zip(left,right))
        total+=imbalance(left.count(t)-k,right.count(t)-k,m)
    return total/(20*comb(m,10)),1-common/m,1-sum(a==b for a,b in zip(left,right))/m


def make(archive,coord,path,data):
    with coord.open(encoding="utf-8") as stream:
        lab={r["V"]+r["H"]:tuple(float(r[k]) for k in ("L*","a*","b*"))
             for r in csv.DictReader(stream,delimiter="\t") if r["H"]!="0"}
    with (path/"edges.csv").open(encoding="utf-8") as stream:
        pairs=[(r["first"],r["second"]) for r in csv.DictReader(stream)]
    all_edges=set()
    for a,b in combinations(lab,2):
        step=abs(int(a[1:])-int(b[1:]))
        if min(step,40-step)+abs(ord(a[0])-ord(b[0]))!=1:
            continue
        if step==39:
            a,b=sorted([a,b],key=lambda p:-int(p[1:]))
        elif step==1:
            a,b=sorted([a,b],key=lambda p:int(p[1:]))
        else:
            a,b=sorted([a,b])
        all_edges.add((a,b))
    assert len(pairs)==len(all_edges)==600 and set(pairs)==all_edges
    matrix=[]
    for a,b in pairs:
        u,v=lab[a],lab[b]
        d=de00(u,v)
        p,q=hypot(*u[1:]),hypot(*v[1:])
        matrix.append([d,d*d,(u[0]+v[0])/2,abs(u[0]-v[0]),(p+q)/2,abs(p-q),
                       (u[1]+v[1])/2,(u[2]+v[2])/2,int(a[0]!=b[0])])
    x=np.array(matrix)
    np.testing.assert_allclose(x,data.x,rtol=0,atol=1e-10)
    regions={i:g for g,idx in IDS.items() for i in idx}
    assert len(regions)==110
    names=read_charts(archive)
    response=[]
    for num,charts in sorted(names.items()):
        rows=[r for r in charts.values() if len(r)==320 and None not in r.values()]
        if len(rows)<10:
            continue
        j=len(response)
        assert (num,regions[num],len(rows))==(data.people[j][0],data.areas[j],data.people[j][3])
        labels={p:[r[p] for r in rows] for p in lab}
        response.append([outcomes(labels[p],labels[q]) for p,q in pairs])
    d10,d,r=np.array(response).transpose(2,0,1)
    for first,second in zip((d10,d,r),(data.d10,data.raw,data.switches)):
        np.testing.assert_allclose(first,second,rtol=0,atol=1e-12)
    print("reconstructed",len(pairs),"edges and",d10.size,"language-edge triples")
    return x,d10,pairs


def predict(x,cal,folds):
    p=np.ones(len(cal))*np.nan
    for keep,check in folds:
        sd=x[keep].std(axis=0)
        sd[sd<1e-12]=np.inf
        a=np.column_stack((np.ones(len(x)),(x-x[keep].mean(axis=0))/sd))
        design=np.vstack((a[keep],np.eye(a.shape[1])[1:]))
        values=np.r_[cal[keep],np.zeros(x.shape[1])]
        p[check]=a[check] @ np.linalg.lstsq(design,values,rcond=None)[0]
    return np.clip(p,0,1)


def validate(archive,lab,geography,path):
    data=load(archive,lab,geography)
    x,y,pairs=make(archive,lab,path,data)
    with (path/"rotations.csv").open(encoding="utf-8") as stream:
        saved=list(csv.DictReader(stream))
    folds=[]
    for first in range(1,41,4):
        check=[i for i,(p,q) in enumerate(pairs) if first<=int(p[1:])<first+4]
        excluded={str(1+(j-1)%40) for j in range(first,first+5)}
        train=[i for i,(p,q) in enumerate(pairs) if p[1:] not in excluded and q[1:] not in excluded]
        assert len(train)==517 and len(check)==60
        folds.append((train,check))
    dictionary={pair:i for i,pair in enumerate(pairs)}
    discrepancies=[]
    sums=np.zeros(40)
    for target,source in permutations(IDS,2):
        ids=[j for j,r in enumerate(data.areas) if r==target]
        donor=y[data.areas==source].mean(axis=0)
        others=[j for j,r in enumerate(data.areas) if r not in {target,source}]
        fit=y[others].mean(axis=0)
        baseline=predict(x,fit,folds)
        for s in range(40):
            def shift(p):
                return p[0]+str((int(p[1:])+s-1)%40+1)
            z=donor[[dictionary[shift(a),shift(b)] for a,b in pairs]]
            full=predict(np.column_stack((x,z)),fit,folds)
            gap=np.abs(baseline-y[ids]).mean()-np.abs(full-y[ids]).mean()
            key=target+"_from_"+source
            discrepancies.append(abs(gap-float(saved[s][key])))
            sums[s]+=gap*len(ids)/(len(y)*3)
        # Replace all target outcomes. Neither fitted prediction may change.
        modified=y.copy()
        modified[ids]=1-y[ids]
        ref=route(x,y,data.areas,target,source,folds)
        alt=route(x,modified,data.areas,target,source,folds)
        for field in ("visual","augmented","direct","intercept"):
            np.testing.assert_array_equal(getattr(ref,field),getattr(alt,field))
        for take,score in folds:
            modified=y.copy()
            modified[np.ix_(others,score)]=1-y[np.ix_(others,score)]
            alt=route(x,modified,data.areas,target,source,folds)
            np.testing.assert_array_equal(ref.augmented[score],alt.augmented[score])
    np.testing.assert_allclose(sums,[float(r["gain"]) for r in saved],atol=1e-11,rtol=0)
    assert max(discrepancies)<1e-11
    print(len(discrepancies),"route-shifts, max absolute difference",max(discrepancies))
    print("all replacement controls passed")


if __name__=="__main__":
    validate(*map(Path,sys.argv[1:]))
