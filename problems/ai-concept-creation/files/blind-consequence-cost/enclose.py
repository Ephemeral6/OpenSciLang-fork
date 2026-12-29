"""Check each discrete witness directly and bound the full continuous box.
Also verify the absolute-loss certificate costs using a direct interval pass.
"""
from decimal import Decimal,ROUND_HALF_EVEN
from itertools import product,combinations
from pathlib import Path
from statistics import median
import csv
import argparse
import json
from functools import lru_cache

ROOT=Path("../../../qbo-disruptions/files")
PREVIOUS=Path("../question-before-principle/results.json")


def load(f):
    return json.loads(Path(f).read_bytes(),parse_float=Decimal)


def roundeven(n):
    return int(Decimal(n).to_integral_value(rounding=ROUND_HALF_EVEN))


def measure(v):
    s=sum(max(v[i]-z for z in v[:i+1]) for i in range(6))
    return roundeven(Decimal(s)/600)


def winds(root,s):
    if s=="A":
        f=root/"qbo-singapore-layer-lead/months.csv"
        with f.open(encoding="utf8",newline="") as fd:
            return [int(r["U50_10"])*10**7 for r in csv.DictReader(fd)][288:]
    f=root/"qbo-igra-paired-days/profiles.csv"
    with f.open(encoding="utf8",newline="") as fd:
        return [roundeven(Decimal(r["u50"])*10**8) if r["u50"] else None
             for r in csv.DictReader(fd) if r["site"]=="MYM00096413"][288:]


def site_data(prev,s):
    def rows(n):return prev["trials"][n+"_final"]["trace"][s]
    def micro(v):return roundeven(v*10**6)
    t=[q["i"] for q in rows("H1")]
    truth=[micro(q["y"]) for q in rows("H1")]
    pred={n:[micro(q["p"]) for q in rows(n)] for n in ("P1","P3","H1","H2","H3","H4")}
    pred["ROW"]=[micro(v) for v in prev["alternative"][s]["predictions"]]
    pred["RIDGE"]=[micro(q["b"]) for q in rows("H2")]
    return t,truth,pred


def confirm_cost(r,f,g,y,t):
    # Construct two completions explicitly with the unseen labels set to
    # one candidate or the other. The revealed entries change only once.
    def val(i,x):return abs(g[i]-x)-abs(f[i]-x)
    n=len(y)
    d=[abs(f[i]-g[i]) for i in range(n)]
    s=[val(i,x) for i,x in enumerate(y)]
    assert sum(s)>0
    a=sorted(range(n),key=lambda i:(-d[i],t[i]))
    assert r["top6"]==[t[i] for i in a[:6]]
    def enough(q,positive=False):
        v=[max(x,0) if positive else x for x in g]
        for size in range(n+1):
            if sum(val(i,x) for i,x in enumerate(v))>0:return size
            if size<n:v[q[size]]=y[q[size]]
        raise ValueError("No strict winner")
    assert enough(a)==r["by_gap"]
    assert enough(range(n))==r["by_time"]
    assert enough(sorted(a,key=lambda i:d[i]+s[i],reverse=True))==r["oracle"]
    m=[max(x,0) for x in f]
    h=[max(x,0) for x in g]
    u=sorted(range(n),key=lambda i:abs(m[i]-h[i]),reverse=True)
    assert enough(u,True)==r["by_nonnegative_width"]
    # Independent recursion for at most six widely separated origins.
    @lru_cache(None)
    def space(i,k):
        if k==0 or i>=n:return 0
        j=i+1
        while j<n and t[j]<t[i]+12:j+=1
        return max(space(i+1,k),d[i]+s[i]+space(j,k-1))
    assert r["spaced_best_lower6"]==space(0,6)-sum(d)
    assert r["direction"]*r["margin"]==sum(s) and r["total_disagreement"]==sum(d)
    assert sum(s[i] for i in a[:6])==r["naive6"]
    assert r["lower6"]==sum(s[i] for i in a[:6])-sum(d[i] for i in a[6:])
    assert r["best_lower6"]==sum(sorted([v+j for v,j in zip(d,s)],reverse=True)[:6])-sum(d)


@lru_cache(None)
def endpoints(L,U):
    # Smallest drawup at each row can be achieved simultaneously.
    vals=[U[0]]
    for a,b in zip(L[1:],U[1:]):
        vals.append(max(a,min(b,min(vals))))
    mn=measure(vals)
    # A convex function reaches its maximum at a vertex of the box.
    mx=max(measure(v) for v in product(*[(a,b) if a!=b else (a,) for a,b in zip(L,U)]))
    assert mn<=mx
    return mn,mx


def validate(s,root,prev,fin,pert):
    x=winds(root,s)
    assert len(x)==144
    used=[k for k in x if k is not None]
    lo,hi=min(used),max(used)
    t,y,pred=site_data(prev,s)
    truth=[measure(x[q-288:q-282]) for q in t]
    assert truth==y
    answer={}
    for name,r in fin["pairs"].items():
        a,b=name.split("/")
        if r["direction"]==-1:a,b=b,a
        confirm_cost(r,pred[a],pred[b],y,t)
    for level in ["0.5","1","2","4"]:
        delta=int(Decimal(level)*10**8)
        bounds={}
        for name,r in pert[level].items():
            a,b=name.split("/")
            if fin["pairs"][name]["direction"]<0:a,b=b,a
            f,g=pred[a],pred[b]
            sel=pert["selected"][name]
            assert sel==fin["pairs"][name]["top6"]
            lock=set(j-288+k for j in sel for k in range(6))
            z=x.copy()
            for j,offset in r["offsets"].items():
                idx=int(j)-288
                assert idx not in lock and 0<=idx<len(x)
                z[idx]+=offset
                assert z[idx] in (max(x[idx]-delta,lo),min(x[idx]+delta,hi),x[idx])
            assert all(z[k]==x[k] for k in lock)
            worst=0
            optimistic=0
            for i,at in enumerate(t):
                def advantage(v):return abs(g[i]-v)-abs(f[i]-v)
                where=range(at-288,at-282)
                lower=tuple(x[q] if q in lock else max(x[q]-delta,lo) for q in where)
                upper=tuple(x[q] if q in lock else min(x[q]+delta,hi) for q in where)
                mn,mx=endpoints(lower,upper)
                v=measure(z[at-288:at-282])
                assert mn<=v<=mx
                worst+=advantage(v)
                optimistic+=min(advantage(mn),advantage(mx))
            assert optimistic<=worst==r["worst"]<=r["original"]==abs(fin["pairs"][name]["margin"])
            assert (worst<0)==r["reversed"] and (worst==0)==r["tied"]
            status="certified" if optimistic>0 else ("reversed" if worst<0 else "unresolved")
            bounds[name]=dict(lower=optimistic,witness=worst,status=status)
        answer[level]=bounds
        print(s,level,[sum(v["status"]==k for v in bounds.values()) for k in
                       ("certified","unresolved","reversed")],bounds["H4/ROW"],flush=True)
    return answer


def controls():
    # Independent enumeration for a box that includes interior values.
    for L in [(0,0,0,0,0,0),(-900,0,900,-300,150,300),(10,800,-12,600,300,900)]:
        U=tuple(x+600 for x in L)
        vals=[measure(v) for v in product(*[(x,x+300,x+600) for x in L])]
        assert (min(vals),max(vals))==endpoints(L,U)
    for v in ((0,0,0,0,0,0),(0,600,600,600,600,600)):
        assert endpoints(v,v)==(measure(v),measure(v))


if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--source",type=Path,default=PREVIOUS)
    a.add_argument("--root",type=Path,default=ROOT)
    a.add_argument("--finite",type=Path,default=Path("finite.json"))
    a.add_argument("--perturb",type=Path,default=Path("perturb.json"))
    a.add_argument("--out",type=Path)
    opt=a.parse_args()
    controls()
    prev=load(opt.source)
    fin,pert=load(opt.finite),load(opt.perturb)
    ans={s:validate(s,opt.root,prev,fin[s],pert[s]) for s in ("A","B")}
    if opt.out:
        with opt.out.open("x",encoding="utf8") as f:json.dump(ans,f,indent=1)
