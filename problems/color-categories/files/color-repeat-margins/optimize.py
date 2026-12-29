"""Construct a witness and an exactly checked bound for the larger sets.

Every equality and bound in the optimization model has integer data.
Floating point optimizer results are rechecked as described below.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from pathlib import Path
import sys
import math
import highspy as H
import numpy as np

from tables import Table, subset, identities, primary, different, load, save


def problem(t):
    # Tuples are (lower,upper,objective,observed,cell,label(s),terms).
    variables=[]
    rhs=t.margins.copy()
    for cell,words in sorted(t.cells.items()):
        if cell not in t.mutable:
            for word in words:
                rhs.subtract(identities(*cell,word))
        elif primary(cell):
            rhs[0,*cell]=1
            for option in t.possible(cell):
                coeff=Counter({(0,*cell):1})
                for word in option:
                    coeff.update(identities(*cell,word)[1:])
                cost=t.coeff[cell[0]]*different(option)
                variables.append((0,1,cost,int(option==words),cell,option,coeff))
        else:
            for v in t.eq[0,*cell]:
                a,b=t.lo[v],t.hi[v]
                if a==b:
                    for k in identities(*v):
                        rhs[k]-=a
                else:
                    variables.append((a,b,0,t.start[v],cell,v[2],Counter(identities(*v))))
    active=sorted(set().union(*(v[-1].keys() for v in variables)))
    order={k:i for i,k in enumerate(active)}
    for k in set(rhs)-set(active):
        assert rhs[k]==0
    rows=[rhs[k] for k in active]
    items=[(l,h,c,y,o,p,[(order[k],v) for k,v in d.items()])
           for l,h,c,y,o,p,d in variables]
    return rows,items


def rebuild(t,items,x):
    changed=defaultdict(list)
    for v in t.start:
        if v[:2] in t.mutable and not primary(v[:2]) and t.lo[v]==t.hi[v]:
            changed[v[:2]].extend([v[2]]*t.lo[v])
    for (_,_,_,_,cell,pat,_),val in zip(items,x):
        if primary(cell):
            if val:
                changed[cell].extend(pat)
        else:
            changed[cell].extend([pat]*val)
    assert set(changed)==t.mutable
    return {**t.cells,**{k:tuple(sorted(v)) for k,v in changed.items()}}


def verify(t,rhs,items,x):
    assert len(x)==len(items)
    lhs=[0]*len(rhs)
    obj=t.fixed
    for value,(lo,hi,c,_,_,_,col) in zip(x,items):
        assert isinstance(value,int) and lo<=value<=hi
        obj+=value*c
        for i,b in col:
            lhs[i]+=value*b
    assert lhs==rhs
    tab=rebuild(t,items,x)
    t.check(tab,obj)
    changes=sum(tab[k]!=t.cells[k] for k in t.main)
    return obj,changes


def build(rhs,items,sgn,seconds):
    model=H.Highs()
    model.setOptionValue("output_flag",False)
    model.setOptionValue("threads",1)
    model.setOptionValue("random_seed",0)
    model.setOptionValue("time_limit",seconds)
    model.setOptionValue("mip_rel_gap",0.)
    model.setOptionValue("mip_abs_gap",0.)
    m,n=len(rhs),len(items)
    assert model.addRows(m,rhs,rhs,0,[0]*(m+1),[],[])==H.HighsStatus.kOk
    starts=[0]
    indices=[]
    weights=[]
    for var in items:
        for i,a in var[-1]:
            indices.append(i)
            weights.append(a)
        starts.append(len(indices))
    assert model.addCols(n,[sgn*v[2] for v in items],[v[0] for v in items],
                         [v[1] for v in items],len(indices),starts,indices,weights)==H.HighsStatus.kOk
    model.setMaximize()
    return model


def upper(t,rhs,items,price,sgn):
    # Weak duality for ANY price vector, no assumption about solver optimality.
    scale=10**7
    y=[round(scale*s) for s in price]
    K=sgn*t.fixed*scale+sum(n*a for n,a in zip(rhs,y))
    for lo,hi,c,_,_,_,column in items:
        k=sgn*scale*c-sum(v*y[i] for i,v in column)
        K+=max(lo*k,hi*k)
    return K//scale


def solve(t,mode,sign,seconds=80):
    rhs,items=problem(t)
    n=len(items)
    start=[r[3] for r in items]
    assert verify(t,rhs,items,start)==(t.observed,0)
    solver=build(rhs,items,sign,seconds)
    solver.run()
    assert solver.getModelStatus()==H.HighsModelStatus.kOptimal
    sol=solver.getSolution()
    bound=upper(t,rhs,items,sol.row_dual,sign)
    print(mode,sign,"LP",len(rhs),n,solver.getObjectiveValue()+sign*t.fixed,bound,
          "frac",sum(abs(x-round(x))>1e-6 for x in sol.col_value),flush=True)
    incumbent=start
    if all(abs(x-round(x))<1e-6 for x in sol.col_value):
        incumbent=[round(x) for x in sol.col_value]
        kind="integral LP"
    else:
        solver.changeColsIntegrality(n,np.arange(n,dtype=np.int32),np.ones(n,dtype=np.uint8))
        assert solver.setSolution(n,np.arange(n,dtype=np.int32),start)==H.HighsStatus.kOk
        solver.run()
        kind=solver.modelStatusToString(solver.getModelStatus())
        if solver.getSolution().value_valid:
            incumbent=[round(x) for x in solver.getSolution().col_value]
    cost,changed=verify(t,rhs,items,incumbent)
    assert sign*cost<=bound and sign*cost>=sign*t.observed
    val=F(t.constant-cost,t.norm)
    end=F(t.constant-sign*bound,t.norm)
    print(mode,sign,"witness",cost,changed,"gap",bound-sign*cost,
          "contrast",float(val),"limit",float(end),kind,flush=True)
    return dict(mode=mode,sign=sign,equalities=len(rhs),variables=n,kind=kind,
                objective=cost,changed=changed,outer_objective=sign*bound,
                witness=float(val),outer=float(end),witness_exact=str(val),
                outer_exact=str(end),reduction=float(1-val/F(t.initial,t.norm)))


def main(src,out):
    data=load(src)[1]["French"]
    reports=[]
    for mode in ("primary","multi","one","all"):
        t=Table(subset(data,mode))
        for sign in (1,-1):
            reports.append(solve(t,mode,sign))
            save(out,"optimization",reports)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main(Path(sys.argv[1]),Path(sys.argv[2]))
