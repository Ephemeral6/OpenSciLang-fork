"""Incidence products -> transitions by exact intersection size. Standard library."""
from math import comb
from fractions import Fraction as F
from collections import defaultdict
from itertools import groupby
from pathlib import Path
import csv
import sys

PAIRS=((0,0),(0,1),(0,2),(1,1),(1,2),(2,2))
STATES=("none","edge","ring","both")


def read(path):
    with path.open(encoding="utf8") as file:
        return list(csv.DictReader(file))


def write(path,rows):
    assert rows
    with path.open("w",encoding="utf8",newline="") as file:
        wr=csv.DictWriter(file,fieldnames=list(rows[0]),lineterminator="\n")
        wr.writeheader()
        for r in rows:
            wr.writerow({k:float(v) if isinstance(v,F) else v for k,v in r.items()})


def quad_form(vec,A,w):
    return sum(x*y*a for x,row in zip(vec,A) for y,a in zip(w,row))


def invert(n,k,marginal,moments):
    # Start from [1, E, U, E*U]. Return counts on [neither, E only, U only, both].
    m=comb(n,k)
    d=comb(n-k,k)
    total=m*d
    e,u,h=marginal
    assert 0<=h<=min(e,u) and e+u-h<=total
    assert len(moments)==k+1 and all(len(t)==6 for t in moments)
    states=[(1,-1,-1,1),(0,1,0,-1),(0,0,1,-1),(0,0,0,1)]
    expected=[total-e-u+h,e-h,u-h,h]
    product=[]
    for j in range(k+1):
        copies=comb(k,j)*comb(n-2*k,k-j)
        A=[[0]*4 for _ in range(4)]
        for i,count in enumerate([total,e,u,h]):
            A[0][i]=A[i][0]=count*copies
        for idx,(a,b) in enumerate(PAIRS):
            A[a+1][b+1]=A[b+1][a+1]=sum((-1)**(l-j)*comb(l,j)*moments[l][idx]
                                         for l in range(j,k+1))
        t=[[quad_form(v,A,w) for w in states] for v in states]
        assert min(min(row) for row in t)>=0 and t==list(map(list,zip(*t)))
        assert list(map(sum,t))==[v*copies for v in expected]
        if not copies:
            assert max(max(row) for row in t)==0
            continue
        if j==k:
            assert all(t[i][i]==expected[i] for i in range(4))
        p=total*copies
        assert t[3][3]==A[3][3]
        delta_e=A[0][1]-A[1][1]
        delta_u=A[0][2]-A[2][2]
        change=sum(t[3][:3])
        z=dict(j=j,partners=copies,total=p,cross=A[1][2],cross_rate=F(A[1][2],p),
               edge_loss=F(delta_e,p),ring_loss=F(delta_u,p),loss=F(change,p),
               loss_given_win=F(change,h*copies) if h else "",
               **{f"t{i}{l}":t[i][l] for i in range(4) for l in range(4)})
        product.append(z)
    assert sum(t["partners"] for t in product)==d
    assert sum(t["cross"] for t in product)==moments[0][1]
    assert sum(t["t33"] for t in product)==moments[0][5]
    return product


def analyze(root,case):
    data=read(root/(case+"_moments.csv"))
    curves=[]
    for key,group in groupby(data,key=lambda x:(int(x["id"]),x["fixed"])):
        rows=list(group)
        assert [int(r["degree"]) for r in rows]==list(range(6))
        z=rows[0]
        n=int(z["n"])
        marginal=[int(z[f]) for f in ("edge","ring","both")]
        moments=[[int(t[f"g{a}{b}"]) for a,b in PAIRS] for t in rows]
        for point in invert(n,5,marginal,moments):
            curves.append(dict(case=case,id=key[0],language=z["language"],area=z["area"],
                               n=n,fixed=key[1],**point))
    return curves


def pairs(rows):
    keyed=defaultdict(dict)
    for p in rows:
        key=p["id"],p["j"]
        assert p["fixed"] not in keyed[key]
        keyed[key][p["fixed"]]=p
    for key,z in keyed.items():
        yield z["train"],z["test"]


def summarize(rows,case):
    results=[]
    for cut in (15,11):
        for area in ("all","AF","AP","NC","SA"):
            for j in range(0 if cut==15 else 4,6):
                subset=[(a,b) for a,b in pairs(rows)
                        if a["j"]==j and a["n"]>=cut and area in ("all",a["area"])]
                n=len(subset)
                assert n
                def stat(field):
                    u=[a[field] for a,b in subset]
                    v=[b[field] for a,b in subset]
                    assert "" not in u+v
                    return {field+"_fix_train":sum(u)/n,field+"_fix_test":sum(v)/n,
                            field+"_train_larger":sum(x>y for x,y in zip(u,v)),
                            field+"_test_larger":sum(y>x for x,y in zip(u,v))}
                results.append(dict(case=case,minimum=cut,area=area,j=j,languages=n,
                                    **stat("cross_rate"),**stat("loss"),**stat("edge_loss"),
                                    **stat("ring_loss"),**stat("loss_given_win")))
    return results


def run(root,cases):
    curves=[]
    summary=[]
    paths=[]
    for case in cases:
        rows=analyze(root,case)
        curves.extend(rows)
        summary.extend(summarize(rows,case))
        by=defaultdict(list)
        for r in rows:
            if r["n"]>=15:
                by[r["id"],r["fixed"]].append(r)
        for (key,role),group in by.items():
            assert [z["j"] for z in group]==list(range(6))
            x=[z["cross_rate"] for z in group]
            diffs=[b-a for a,b in zip(x,x[1:])]
            err=[z-((5-i)*x[0]+i*x[5])/5 for i,z in enumerate(x)]
            paths.append(dict(case=case,id=key,language=group[0]["language"],
                              fixed=role,drops=sum(d<0 for d in diffs),
                              min_change=min(diffs),max_change=max(diffs),
                              max_distance=max(map(abs,err)),signed_min=min(err),signed_max=max(err)))
    write(root/"counts.csv",curves)
    write(root/"statistics.csv",summary)
    write(root/"paths.csv",paths)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    run(Path(sys.argv[1]),sys.argv[2:] or ["primary","start2"])
