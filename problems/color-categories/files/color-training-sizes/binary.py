"""Exact two-word, three-edge control with disjoint speakers and nested OLS."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import sys
from audit import interpolate,save


def solve():
    # A value +/-1 means a switch in the given direction, 0 means no switch.
    x=[(1,0,0)]*4+[(0,1,1)]*3+[(0,-1,0)]*3
    def value(group,j):
        return F(sum(x[i][j]*x[k][j] for i,k in combinations(group,2)),comb(len(group),2))
    rows=[]
    gains={}
    ids=range(len(x))
    for m in range(2,9):
        total=0
        n=0
        for train in combinations(ids,m):
            u,v=value(train,0),value(train,1)
            baseline=(u+v)/2
            extended=(3*u+v)/4
            for test in combinations([i for i in ids if i not in train],2):
                y=value(test,2)
                total+=(baseline-y)**2-(extended-y)**2
                n+=1
        assert n==comb(10,m)*comb(10-m,2)
        g=total/n
        gains[m]=g
        rows.append(dict(m=m,splits=n,expected_gain=str(g),scaled=str(g*m*(m-1))))
    for m,g in gains.items():
        assert interpolate(gains,m)==g
        assert g*m*(m-1)==F(11*m*(m-1)-108*(m-1)+180,1680)
    assert [g>0 for g in gains.values()]==[True,True,False,False,False,False,True]
    return rows


if __name__=="__main__":
    rows=solve()
    print("exact control",rows)
    save(Path(sys.argv[1]),"binary",rows)
