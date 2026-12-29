"""Independent generating-polynomial check of the five samples and MAE geometry."""
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import comb
from pathlib import Path
import sys
from design import load,save,GROUPS


@lru_cache(None)
def tail(N,k,positive):
    # Coefficient of t^k z^j in product_u(1+t*(1-p_u+p_u*z)).
    rows=[[0]*(k+1) for _ in range(k+1)]
    rows[0][0]=1
    den=1
    for done,p in enumerate(positive):
        m,n=p.numerator,p.denominator
        new=[[0]*(k+1) for _ in range(k+1)]
        for i in range(min(done,k)+1):
            for j in range(i+1):
                a=rows[i][j]
                new[i][j]+=n*a
                if i<k:
                    new[i+1][j]+=(n-m)*a
                    new[i+1][j+1]+=m*a
        rows=new
        den*=n
    rest=N-len(positive)
    counts=[sum(rows[k-h][j]*comb(rest,h) for h in range(min(k,rest)+1))
            for j in range(k+1)]
    assert sum(counts)==den*comb(N,k)
    return tuple(F(sum(counts[r:]),sum(counts)) for r in range(1,k+1))


def distribution(cells):
    pos=defaultdict(list)
    for records in cells.values():
        for name,n in Counter(v for v,t in records).items():
            pos[name].append(F(n,len(records)))
    return {t:tail(len(cells),10,tuple(sorted(v))) for t,v in pos.items()}


def contrast(a,b):
    return 1-sum((x*y for t in a.keys()&b.keys() for x,y in zip(a[t],b[t])),F(0))/10


def quantities(r):
    a,b,c,d,t=r
    mu=(a+b+c+d)/4
    u=abs(t-mu)
    h,j,k=(abs(f-mu) for f in ((a+b)/2,(a+c)/2,(a+d)/2))
    def effect(v):
        return max(v,h)-(max(v,j)+max(v,k))/2
    gap=effect(u)
    preds=[(x+y)/2 for x,y in [(a,b),(c,d),(a,c),(b,d),(a,d),(b,c)]]
    def test(q):
        return sum(q(x) for x in preds[:2])/2-sum(q(x) for x in preds[2:])/4
    assert test(lambda v:abs(v-t))==gap
    assert test(lambda v:(v-t)**2)==h*h-(j*j+k*k)/2
    vals=[effect(s) for s in (F(0),h,j,k)]
    assert min(vals)<=gap<=max(vals)
    where=("below" if t<min(preds) else "above" if t>max(preds)
           else "edge" if t in (min(preds),max(preds)) else "inside")
    kind="largest" if h>max(j,k) else "smallest" if h<min(j,k) else "middle_or_tied"
    if where!="inside":
        assert gap==0
    if kind=="largest":
        assert gap>=0
    if kind=="smallest":
        assert gap<=0
    return where,kind,gap,min(vals),max(vals)


def run(src,out):
    chips,data,tot=load(src)
    keep={c for c in chips if min(len(v[c]) for v in data.values())>=10}
    X={c:tuple(F(chips[c][x]) for x in ("CAM16_J_UCS","CAM16_a_UCS","CAM16_b_UCS"))
       for c in chips}
    # Squared integer distances in the coordinates exactly as serialized.
    from math import lcm
    unit=lcm(*(v.denominator for t in X.values() for v in t))
    xyz={k:tuple(int(z*unit) for z in coord) for k,coord in X.items()}
    def order(i,j):
        return sum((x-y)**2 for x,y in zip(xyz[i],xyz[j])),int(j)
    ij=set()
    for i in keep:
        neighbours=sorted((j for j in chips if j!=i),key=lambda j:order(i,j))
        for j in neighbours[:10]:
            if j in keep:
                ij.add(tuple(sorted((i,j),key=int)))
    with (out/"edges.csv").open(encoding="utf8") as fp:
        check={(row["chip_a"],row["chip_b"]):row for row in csv.DictReader(fp)}
    assert set(check)==ij
    tables=[{k:distribution(data[name][k]) for k in keep} for name in GROUPS]
    classes=defaultdict(list)
    pos=neg=zero=0
    worst=0
    for i,j in sorted(ij):
        r=[contrast(G[i],G[j]) for G in tables]
        row=check[i,j]
        worst=max(worst,*[abs(float(a)-float(row[k])) for a,k in zip(r,"ABCDH")])
        place,kind,d,lo,hi=quantities(r)
        assert abs(float(row["gain"])-float(d))<2.e-14
        pos+=d>0
        neg+=d<0
        zero+=d==0
        for label,value in [("position",place),("spread",kind),("total","all")]:
            classes[label,value].append((d,lo,hi))
    print("exact counts",len(ij),pos,neg,zero,"largest difference",worst)
    assert worst<2.e-14
    rows=[]
    for (kind,label),vals in sorted(classes.items()):
        ds,mi,ma=zip(*vals)
        rows.append(dict(group=kind,label=label,edges=len(ds),better=sum(v>0 for v in ds),
                         worse=sum(v<0 for v in ds),ties=sum(v==0 for v in ds),
                         mean_gain=float(sum(ds)/len(ds)),sum_gain=float(sum(ds)),
                         possible_min=float(sum(mi)/len(ds)),possible_max=float(sum(ma)/len(ds))))
    save(out,"exact",rows)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
