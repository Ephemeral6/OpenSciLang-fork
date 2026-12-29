"""Certify the largest achievable reduction with all French rows eligible.

The search for one binary split is mechanical. No private variable index or
row data are exported. For each child a rounded price vector is sufficient:
we re-evaluate its bound with exact integer arithmetic.
"""
from fractions import Fraction as F
from pathlib import Path
import sys

import highspy as H
import numpy as np

from tables import load,save,Table,subset
from optimize import problem,build,upper


def certify(t,objective):
    rhs,items=problem(t)
    model=build(rhs,items,1,150)
    model.run()
    ok=H.HighsModelStatus.kOptimal
    assert model.getModelStatus()==ok
    original=model.getBasis()
    sol=model.getSolution()
    val=np.array(sol.col_value)
    parent=upper(t,rhs,items,sol.row_dual,1)
    assert parent>=objective
    # Prove every coefficient domain in the candidate list is binary.
    options=[j for j,it in enumerate(items) if it[2]>0]
    assert all(items[i][:2]==(0,1) for i in options)
    options.sort(key=lambda i:(-min(val[i],1-val[i]),-items[i][2]))
    for i in options:
        branches=[]
        old=items[i]
        for v in (0,1):
            assert model.changeColBounds(i,v,v)==H.HighsStatus.kOk
            model.setBasis(original)
            model.run()
            if model.getModelStatus()!=ok:
                # No pruning based on the floating point status alone.
                break
            prices=model.getSolution().row_dual
            items[i]=(v,v,*old[2:])
            bound=upper(t,rhs,items,prices,1)
            items[i]=old
            branches.append(bound)
            if bound>objective:
                break
        model.changeColBounds(i,0,1)
        if len(branches)==2 and max(branches)<=objective:
            assert max(branches)==objective
            return parent,sorted(branches)
    raise ValueError("no single split closed this certificate on this run")


def run(src,out):
    tab=Table(subset(load(src)[1]["French"],"all"))
    # Re-solve the witness problem and verify every margin and the score.
    from optimize import solve
    rec=solve(tab,"all",1,150)
    cost=rec["objective"]
    parent,children=certify(tab,cost)
    w=F(tab.constant-cost,tab.norm)
    drop=F(cost-tab.observed,tab.initial)
    assert 0 < drop < F(1,2)
    print("upper limits",parent,children,"attained",cost,w,drop)
    summary=dict(parent=parent,smaller=children[0],larger=children[1],
                 witnessed=cost,observed=tab.observed,denom=tab.norm,
                 constant=tab.constant,remaining=str(w),reduction=str(drop))
    save(out,"split",[summary])


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(*map(Path,sys.argv[1:3]))
