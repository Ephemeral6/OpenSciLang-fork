"""Independent exhaustive cell check on selected full peak planes.

Use a single integer denominator per grid and expand all joint r-z blocks.
This is a more expensive cross-check of the factored proof in coupling.py.
"""
import time
from pathlib import Path
import sys

import numpy as np

from certify import close, data, endpoint, exact_dyadics, factors, save, shifted
from coupling import J, construct, psd


def expand(A,B,model):
    U,V = model.left,model.right
    a,b = U.mass,V.mass
    r,s,z = model.T
    g = model.g
    assert g>0
    # Multiply every joint cell by g J z A_mass B_mass. In particular the
    # two rank-one products are always nonnegative, with no (0,0) entry.
    denom = g*J*z*a*b
    plus,minus = model.L,model.K
    base = tuple((J-g)*z*x for x in model.T)
    cols = [[0,0,0] for _ in B]
    checked = 0
    for i,m in enumerate(A):
        ui,vi = U.plus[i],U.minus[i]
        f = U.coeff[i]
        ri = U.residual[i]
        row = [0,0,0]
        for j,n in enumerate(B):
            h = V.coeff[j]
            p,q = ui*V.plus[j]*a*b, vi*V.minus[j]*a*b
            pk,qk,sub = g*a*h, g*b*f, g*f*h
            cj = V.residual[j]
            cell = tuple(p*plus[d]+q*minus[d]+pk*ri[d]+qk*cj[d]-sub*base[d]
                         for d in range(3))
            assert psd(cell)
            if i==j==0:
                assert cell==(0,0,0)
            if i==j and i in (0,1,len(A)//2):
                assert tuple(x*denom for x in model.cell(i,j))==cell
            for d in range(3):
                row[d]+=cell[d]
                cols[j][d]+=cell[d]
            checked+=1
        assert row==[denom*x for x in m]
    for j,n in enumerate(B):
        assert cols[j]==[denom*x for x in n]
    return checked


def run(raw,out,selected):
    rows=[]
    for c in selected:
        sha,p,ids,n,t,re,u,aa,bb = data(raw,c)
        j = int(np.argmax(p[ids,5]))
        a,b,_=exact_dyadics(aa[j],bb[j])
        for beta in factors(n):
            A,B,_ = close(a,b,beta)
            for key,s in [("top",endpoint(A)*0),("bottom",endpoint(A))]:
                start=time.monotonic()
                P,Q=shifted(A,s),shifted(B,s)
                grid=construct(P,Q)
                count=expand(P,Q,grid)
                assert count==t*n//2
                print(c,beta,key,count,round(time.monotonic()-start,1),flush=True)
                rows.append(dict(case=c,index0=ids[j],beta_num=beta,end=key,
                                 cells_psd=count,zero_corner=1,rows_exact=t,columns_exact=n//2))
        save(out,"expanded",rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3:] or ("180","1K"))
