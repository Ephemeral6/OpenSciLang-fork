"""Which languages gain on both WCS tasks for every feasible panel size?"""
import csv
from pathlib import Path
import sys
from collections import Counter
from math import comb
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-perimeter"))
from frame import Board,prepare,sources,save,AREAS
from inputs import designs,sectors,screen

TOL=1.e-12


def predicted(X,B,folds):
    # Raw design, intercept and direct least squares on all response columns.
    Z=np.column_stack((np.ones(len(X)),X))
    A=np.empty_like(B)
    checks=np.zeros(len(B))
    for tr,te in folds:
        beta,_,rank,_=np.linalg.lstsq(Z[tr],B[tr],rcond=None)
        assert rank==Z.shape[1]
        A[te]=Z[te] @ beta
        checks[te]+=1
    assert (checks==1).all()
    return A


def products(n,X,Y):
    # Average products for disjoint, overlapping and identical speaker pairs.
    a,b=np.triu_indices(n,1)
    N=comb(n,2)
    pair=(X*Y).sum()
    vertex=0.
    for i in range(n):
        mask=(a==i)|(b==i)
        vertex+=X[:,mask].sum(axis=1) @ Y[:,mask].sum(axis=1)
    one=vertex-2*pair
    zero=(X.sum(axis=1) @ Y.sum(axis=1))-pair-one
    return np.array([zero/comb(n-2,2),one/(2*(n-2)),pair])/(N*len(X))


def coeff(n,Y,base,plus):
    # Polarization needs just one product each for the two contributions.
    q0,q1,q2=products(n,base-plus,base+plus)
    h=products(n,base-plus,Y)[0]
    return q0-2*h,4*(q1-q0),2*(q2-2*q1+q0)


def sign(x):
    return "+" if x>TOL else "-" if x < -TOL else "0"


def solve(people,V,origin,case):
    board=Board()
    curves=[]
    summaries=[]
    for g in AREAS:
        src=sources(people,g)
        U=designs(V,src)
        ring=board.design(board.inputs(V,src))
        rules=[(U["base"],U["plus"],list(sectors(start=origin))),(ring[0],ring[1],board.blocks(start=origin))]
        for item in [p for p in people if p.area==g]:
            n=item.n
            key=dict(case=case,id=item.code,language=item.name,area=g,n=n)
            val={}
            coefs=[]
            for metric,Y,(X,Z,folds) in zip(("edge","ring"),(item.B,board.W @ item.B),rules):
                F=predicted(X,Y,folds)
                P=predicted(Z,Y,folds)
                a,b,c=coeff(n,Y,F,P)
                val[metric+"_a"]=a
                val[metric+"_b"]=b
                val[metric+"_c"]=c
                coefs.append((a,b,c))
            signs=[]
            for m in range(2,n-1):
                d=[a+b/m+c/(m*(m-1)) for a,b,c in coefs]
                sig="".join(map(sign,d))
                signs.append(sig)
                curves.append(dict(**key,m=m,edge=d[0],ring=d[1],signs=sig))
            def transitions(j):
                return sum(x[j]!=y[j] for x,y in zip(signs,signs[1:]))
            summaries.append(dict(**key,**val,m2=signs[0],m5=signs[3],maximum=signs[-1],
                                  common=signs[0] if len(set(signs[:7]))==1 else "varies",
                                  all_sizes=signs[0] if len(set(signs))==1 else "varies",
                                  edge_changes=transitions(0),ring_changes=transitions(1)))
    return curves,summaries


def checks(out,first,second,primary):
    def rows(root):
        with (root/"training.csv").open(encoding="utf8") as f:
            return list(csv.DictReader(f))
    tests=[]
    for source,field,key in [(first,"id","edge"),(second,"code","ring")]:
        ref={(int(t[field]),int(t["training"])):float(t["gain"]) for t in rows(source)}
        result={(u["id"],u["m"]):u[key] for u in primary if u["m"]<=8}
        assert set(ref)==set(result) and len(result)==553
        error=max(abs(val-ref[i]) for i,val in result.items())
        assert error<1.e-12
        tests.append(dict(metric=key,n=len(ref),max_error=error,
                          signs_equal=sum(sign(result[i])==sign(x) for i,x in ref.items())))
    print(tests)
    save(out,"checks",tests)


def run(raw,root1,root2,out):
    people,V=prepare(*raw)
    rows=[]
    labels=["++","+-","-+","--"]
    summaries=[]
    for label,pop,k in [("primary",people,0),("start2",people,1),("start3",people,2),
                         ("start4",people,3),("screen",screen(people),0)]:
        points,table=solve(pop,V,k,label)
        assert all(x["signs"] in labels for x in points)
        if label=="primary":
            checks(out,root1,root2,points)
            save(out,"curves",points)
            joint=[]
            for m in range(2,9):
                subset=[t for t in points if t["m"]==m]
                a=Counter(t["signs"] for t in subset)
                assert len(subset)==79
                joint.append(dict(m=m,both=a["++"],only_edge=a["+-"],only_ring=a["-+"],
                                  neither=a["--"],edge_mean=np.mean([t["edge"] for t in subset]),
                                  ring_mean=np.mean([t["ring"] for t in subset])))
            save(out,"by_size",joint)
        for key in ("m2","m5","maximum","common","all_sizes"):
            counts=Counter(t[key] for t in table)
            summaries.append(dict(case=label,rule=key,languages=len(pop),both=counts["++"],
                                  only_edge=counts["+-"],only_ring=counts["-+"],
                                  neither=counts["--"],varies=counts["varies"]))
        print(label,"all",Counter(t["all_sizes"] for t in table),
              "last",Counter(t["maximum"] for t in table),flush=True)
        rows.extend(table)
    save(out,"coefficients",rows)
    save(out,"summary",summaries)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    run([Path(p) for p in sys.argv[1:4]],*[Path(p) for p in sys.argv[4:7]])
