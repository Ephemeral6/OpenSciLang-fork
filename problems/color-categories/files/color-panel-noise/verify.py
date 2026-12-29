"""Independent direct tests of finite-panel loss correction.

An artificial speaker supplies one of two opposite directions on an edge.
The pair kernel is the product of their directions, exactly the WCS half
inner product on a two-term edge where everybody switches.
"""
from fractions import Fraction as F
from itertools import combinations,product
from math import prod
from pathlib import Path
import sys
import numpy as np
from signal_parts import prepare,Board,save,compute


def average(xs):
    seq=list(xs)
    return F(sum(seq),len(seq))


def example(p,clones=False):
    target=(2*p-1)**2
    vals={}
    for x in product((-1,1),repeat=5):
        weight=(p if x[0]==1 else 1-p) if clones else 1
        if clones and len(set(x))>1:
            continue
        if not clones:
            weight=prod([p if i==1 else 1-p for i in x])
        pairs=list(combinations(range(5),2))
        q0=average(x[i]*x[j]*x[k]*x[l] for i,j in pairs for k,l in pairs
                   if not {i,j}&{k,l})
        for i,j in pairs:
            # A fixed affine predictor from a training pair.
            fit=F(1,8)+F(x[i]*x[j],3)
            leave=average(x[k]*x[l] for k,l in pairs if not {i,j}&{k,l})
            # A control reuses the training pair to evaluate itself.
            reuse=x[i]*x[j]
            for key,value in (("q0",q0),("raw",(fit-leave)**2),
                              ("target",(fit-target)**2),("correction",leave**2-q0),
                              ("wrong",(fit-reuse)**2-(reuse**2-q0))):
                vals[key]=vals.get(key,F(0))+weight*value/10
    estimate=vals["raw"]-vals["correction"]
    if clones:
        assert estimate!=vals["target"] and vals["q0"]!=target**2
    else:
        assert estimate==vals["target"] and vals["q0"]==target**2
        assert (vals["wrong"]!=vals["target"])==(p!=1)
    return dict(p=str(p),clones=clones,truth=str(target),estimate=str(estimate),
                **{k:str(v) for k,v in vals.items()})


def disjoint_partition(B,m):
    # Directly enumerate the three ways to divide four respondents into
    # two unlabelled pairs. Integer scale is 16 per perimeter field.
    edges=list(combinations(range(m),2))
    col={k:i for i,k in enumerate(edges)}
    ints=np.rint(B*16).astype(np.int64)
    np.testing.assert_array_equal(B*16,ints)
    first=[]
    second=[]
    for i,j,k,l in combinations(range(m),4):
        first.extend((col[i,j],col[i,k],col[i,l]))
        second.extend((col[k,l],col[j,l],col[j,k]))
    total=np.zeros(len(B),dtype=np.int64)
    for j in range(0,len(first),500):
        total+=np.sum(ints[:,first[j:j+500]]*ints[:,second[j:j+500]],axis=1)
    return total/(len(first)*256),len(first)


def main(raw,out):
    tests=[example(p) for p in (F(1),F(1,2),F(3,4))]
    tests.append(example(F(3,4),True))
    print("exact examples",tests)
    save(out,"examples",tests)
    people,V=prepare(*raw)
    b=Board()
    summaries=[]
    for row in compute(people,V,b):
        p=row.item
        q0,count=disjoint_partition(b.items(p).B,p.n)
        diff=abs(q0-row.q0)
        assert diff.max()<5.e-16
        summaries.append(dict(code=p.code,n=p.n,pairings=count,maximum=diff.max()))
    print("partitions",sum(r["pairings"] for r in summaries),"worst",max(r["maximum"] for r in summaries))
    save(out,"partitions",summaries)


if __name__=="__main__":
    main([Path(q) for q in sys.argv[1:4]],Path(sys.argv[4]))
