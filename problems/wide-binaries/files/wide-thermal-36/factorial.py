"""All combinations of the three changing inputs in the two 75-row tables."""
from dataclasses import replace
from itertools import permutations
from pathlib import Path
from time import perf_counter
import sys
import numpy as np

from conditional import propose,pointwise,direct
from orbit_data import inputs,OTHER,write

FACTORS=("sky","radial","radial_error")


def mixed(old,new,mask):
    assert old.mass==new.mass and old.s==new.s and old.d==new.d
    assert old.ell==new.ell and old.width==new.width
    assert (old.sigma[:2]==new.sigma[:2]).all() and (old.sky==new.sky).all()
    y=old.y.copy()
    if mask&1:
        y[:2]=new.y[:2]
    if mask&2:
        y[2]=new.y[2]
    return replace(old,y=y,sigma=new.sigma if mask&4 else old.sigma)


def parts(values):
    # Attribute the change by averaging the marginal effect in all six orders.
    effects=np.zeros((6,3))
    for i,order in enumerate(permutations(range(3))):
        a=0
        for j in order:
            b=a+(1<<j)
            effects[i,j]=values[b]-values[a]
            a=b
        assert abs(effects[i].sum()-(values[7]-values[0]))<1e-10
    return effects


def main(root,dest):
    data,groups=inputs(root)
    original,_=inputs(root,OTHER)
    dest.mkdir(parents=True,exist_ok=True)
    t=np.linspace(-.20,.50,561)
    g=10.**(2*t)
    batches=8
    start=perf_counter()
    union=set(groups["st"])|set(groups["v5"])
    table=np.zeros((8,batches,len(data),len(t)))
    for a,b in zip(original,data):
        if a.i not in union:
            continue
        for mask in range(8):
            r=mixed(a,b,mask)
            for j in range(batches):
                u=propose(r,14,40+j)
                table[mask,j,r.i-1]=pointwise(u,g)
        if a.i%5==0:
            print(a.i,"time",round(perf_counter()-start,2),flush=True)
    grid=[]
    summaries=[]
    for key,ids in groups.items():
        med=np.zeros(8)
        indiv=np.zeros((batches,8))
        for mask in range(8):
            pooled=direct(table[mask].mean(axis=0),t,ids)
            med[mask]=pooled[1]
            indiv[:,mask]=[direct(v,t,ids)[1] for v in table[mask]]
            se=indiv[:,mask].std(ddof=1)/np.sqrt(batches)
            grid.append([key,mask,*[int(bool(mask&(1<<i))) for i in range(3)],
                         *pooled[:3],10**(2*med[mask]),se])
        a=parts(med)
        between=np.asarray([parts(m).mean(axis=0) for m in indiv])
        print(key,"eight",np.round(med,6),"average effects",np.round(a.mean(axis=0),6))
        for j,k in enumerate(FACTORS):
            summaries.append([key,k,med[7]-med[0],a[:,j].mean(),a[:,j].min(),a[:,j].max(),
                              between[:,j].std(ddof=1)/np.sqrt(batches)])
    write(dest/"factorial.csv","selection mask sky radial radial_error q16 median q84 gamma50 se",grid)
    write(dest/"attribution.csv","selection changed total change order_min order_max batch_se",summaries)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
