"""Finite survey calculation for uniform samples of whole language maps."""
from collections import Counter
from math import comb,lcm
from pathlib import Path
import sys
import time

import numpy as np

BASE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(BASE/"color-region-holdout"))
from dataset import load, PAIRS, PLACES, NAMES, responses
from fit import abs_sum
from evaluate import save
from subset_sums import controls,totals


def integer_maps(archive,data):
    size={r[3] for r in data.people}
    scale=lcm(*(10*comb(m,10) for m in size))
    assert scale==26771144400 and min(size)==10 and max(size)==25
    maps=[]
    for i,name,answers in responses(archive):
        assert i==data.people[len(maps)][0]
        m=len(answers["B1"])
        unit=scale//(10*comb(m,10))
        row=[]
        for p,q,_ in PAIRS:
            counts=Counter((a,b) for a,b in zip(answers[NAMES[p]],answers[NAMES[q]]) if a!=b)
            left,right=Counter(),Counter()
            for (a,b),n in counts.items():
                left[a]+=n
                right[b]+=n
            total=sum(abs_sum(m,10,left[t],right[t]) for t in left.keys()|right.keys())
            assert total%2==0
            row.append((total//2)*unit)
        maps.append(row)
    maps=np.array(maps,dtype=np.int64)
    np.testing.assert_allclose(maps/scale,data.d10,rtol=0,atol=2e-16)
    return scale,maps


def calculate(archive,lab,loc,out):
    controls()
    out.mkdir(parents=True,exist_ok=False)
    data=load(archive,lab,loc)
    scale,maps=integer_maps(archive,data)
    rows=[]
    for source in PLACES:
        tic=time.perf_counter()
        ids=np.flatnonzero(data.areas!=source)
        x=maps[data.areas==source]
        n,e=x.shape
        result=totals(x,maps[ids],scale)
        for j,t in enumerate(ids):
            prev_num,prev_den=1,1
            for k in range(1,n+1):
                numerator=result[j,k-1]
                den=scale*e*k*comb(n,k)
                assert isinstance(numerator,int)
                assert prev_num*den>=numerator*prev_den
                rows.append([data.people[t][0],data.areas[t],source,n,k,comb(n,k),
                             numerator,den,numerator/den])
                prev_num,prev_den=numerator,den
        print(source,n,e,len(result),"seconds",round(time.perf_counter()-tic,2),flush=True)
    save(out,"expectations","language target source n k subsets numerator denominator mae",rows)


if __name__=="__main__":
    calculate(*map(Path,sys.argv[1:]))
