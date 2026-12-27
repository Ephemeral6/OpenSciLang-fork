"""Enumerate each whole-chart sample for sizes one through seven."""
from fractions import Fraction
from itertools import combinations,islice
from math import comb
from pathlib import Path
import sys
import time

import numpy as np
from numba import njit

from expectation import integer_maps,load,save
from reference import EPS,GROUPS,expectations,references


@njit
def distances(indices,x,y):
    # Independent direct calculation. Keep one shared subset across all edges
    # and all target languages, with no sorting by individual chip pair.
    output=np.empty((len(indices),len(y)),dtype=np.int64)
    z=np.empty(x.shape[1],dtype=np.int64)
    for b in range(len(indices)):
        z.fill(0)
        for index in indices[b]:
            for j in range(len(z)):
                z[j]+=x[index,j]
        k=indices.shape[1]
        for i in range(len(y)):
            score=0
            for j in range(len(z)):
                score+=abs(z[j]-k*y[i,j])
            output[b,i]=score
    return output


def enumerate_all(archive,lab,loc,out):
    data=load(archive,lab,loc)
    ref=references(data)
    scaled,maps=integer_maps(archive,data)
    expected=expectations(out)
    route_rows,individual,examples,common=[],[],[],[]
    checks=0
    for source in GROUPS:
        tic=time.perf_counter()
        sel=np.flatnonzero(data.areas==source)
        ids=np.flatnonzero(data.areas!=source)
        x,y=maps[sel],maps[ids]
        n=len(sel)
        targets=[t for t in GROUPS if t!=source]
        mask={t:(data.areas[ids]==t) for t in targets}
        linear,strong,_=np.array([ref[data.people[i][0],source] for i in ids]).T
        for k in range(1,8):
            count=comb(n,k)
            per_person=np.zeros((2,len(y)),dtype=np.int64)
            total=np.zeros(len(y),dtype=object)
            den=scaled*k*x.shape[1]
            assert 4096*den<2**63 and len(y)*den<2**63
            regional=np.empty((count,len(targets)))
            same_subset=[]
            iterator=combinations(range(n),k)
            start=0
            while start<count:
                batch=np.array(list(islice(iterator,4096)),dtype=np.int64)
                scores=distances(batch,x,y)
                total+=scores.sum(axis=0).astype(object)
                for j,baseline in enumerate((linear,strong)):
                    per_person[j]+=np.count_nonzero(scores/den<baseline-EPS,axis=0)
                for j,t in enumerate(targets):
                    regional[start:start+len(batch),j]=scores[:,mask[t]].sum(axis=1)/(den*mask[t].sum())
                if k==2:
                    same_subset.extend(batch)
                start+=len(batch)
            assert start==count and next(iterator,None) is None
            for j,i in enumerate(ids):
                code=data.people[i][0]
                assert Fraction(int(total[j]),den*count)==expected[code,source,k]
                checks+=1
                individual.append([code,data.areas[i],source,k,count,*per_person[:,j]])
            wins=[]
            for j,t in enumerate(targets):
                a=regional[:,j]
                baseline=linear[mask[t]].mean()
                kernel=strong[mask[t]].mean()
                wins.append(a<baseline-EPS)
                quant=np.quantile(a,[.1,.5,.9],method="inverted_cdf")
                route_rows.append([t,source,k,count,baseline,kernel,a.mean(),a.min(),*quant,a.max(),
                                   sum(wins[-1]),np.sum(a<kernel-EPS),np.sum(abs(a-baseline)<=EPS)])
                if k==2:
                    for tag,pos in [("minimum",a.argmin()),("maximum",a.argmax())]:
                        first,second=[data.people[sel[u]] for u in same_subset[pos]]
                        examples.append([t,source,tag,first[0],first[1],second[0],second[1],a[pos],baseline])
            win_count=np.sum(wins,axis=0)
            common.append([source,k,count,*[sum(win_count==i) for i in range(4)]])
        print(source,n,"subsets",sum(comb(n,k) for k in range(1,8)),
              "seconds",round(time.perf_counter()-tic,2),flush=True)
    print("exact mean checks",checks)
    save(out,"subsets","target source k count visual kernel mae minimum q10 median q90 maximum "
         "wins kernel_wins ties",route_rows)
    save(out,"individual_wins","language target source k count wins kernel_wins",individual)
    save(out,"examples","target source extreme id1 first id2 second mae visual",examples)
    save(out,"joint_wins","source k count none one two three",common)


if __name__=="__main__":
    enumerate_all(*map(Path,sys.argv[1:]))
