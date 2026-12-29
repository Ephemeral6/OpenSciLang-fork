"""Post hoc test: the same monotone recoding must reverse both sites.
Produce an exact primal witness and a matching lower bound on distortion.
Units are integer millionths. Fractions are serialized as rational strings.
"""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from argparse import ArgumentParser
import json
from weights import NAMES,SOURCE,SLOPES,panel


def curves(a,b,y,where,m):
    # Difference of the two absolute errors after a common transform,
    # expressed by coefficients of successive increments.
    jumps=[0]*m
    for pred,sign in ((b,1),(a,-1)):
        for p,r in zip(pred,y,strict=True):
            u,v=sorted((where[p],where[r]))
            jumps[u]+=sign
            jumps[v]-=sign
    current=0
    counts=[]
    for x in jumps[:-1]:
        current+=x
        counts.append(current)
    assert current+jumps[-1]==0
    return counts


def certify(left,right):
    # left and right give advantages (normalized by the untransformed
    # winner's margin) that can be erased by increasing the individual slopes.
    options={F(0),F(1)}
    for a,b in zip(left,right):
        if a*b<0:options.add(b/(b-a))
    def rates(x):
        return [x*a+(1-x)*b for a,b in zip(left,right)]
    def cost(x):
        return sum((max(F(0),z) for z in rates(x)),F(0))
    best,theta=min((cost(x),x) for x in options)
    r=rates(theta)
    v=[F(x>0) for x in r]
    ties=[i for i,x in enumerate(r) if not x]
    def gaps():
        return [sum((z*q for z,q in zip(column,v)),F(0)) for column in (left,right)]
    if theta in (0,1):
        other=left if not theta else right
        for i in ties:v[i]=F(other[i]>0)
    else:
        # Starting at the smallest value of the difference L-R on this face,
        # fill only enough zero-cost coordinates to reach exact equality.
        for i in ties:v[i]=F(left[i]<right[i])
        l,b=gaps()
        need=b-l
        assert need>=0
        for i in ties:
            change=left[i]-right[i]
            if not change:continue
            fraction=min(F(1),need/abs(change))
            v[i]+=fraction if change>0 else -fraction
            need-=abs(change)*fraction
        assert need==0
    actual=gaps()
    assert min(actual)==best and all(0<=x<=1 for x in v)
    return best,theta,v,actual


def record(f,g,tables):
    knots=sorted({v for y,p in tables for v in (y+p[f]+p[g])})
    at={v:i for i,v in enumerate(knots)}
    widths=[b-a for a,b in zip(knots,knots[1:])]
    d=[]
    for y,p in tables:
        c=curves(p[f],p[g],y,at,len(knots))
        d.append([cnt*w for cnt,w in zip(c,widths)])
    total=list(map(sum,d))
    if total[0]*total[1]<=0:return None
    gain=[[-F(w,baseline) for w in col] for col,baseline in zip(d,total)]
    val,t,v,site=certify(*gain)
    # Give an explicit witness at the next simple slope ratio strictly
    # above the joint boundary, plus a witness at the exact tie boundary.
    ratio=1+1/val if val else None
    winner=f if total[0]>0 else g
    return dict(winner=winner,theta=str(t),capacity=str(val),
          site_erasures=list(map(str,site)),ratio=str(ratio) if val else None,
          total_margins=list(map(abs,total)),
          nonzero=[[knots[i],knots[i+1],str(v[i])] for i in range(len(v)) if v[i]])


def run(src):
    data=[panel(src,s) for s in ("A","B")]
    tables=[(y,p) for t,y,p,m in data]
    pairs={}
    for f,g in combinations(NAMES,2):
        out=record(f,g,tables)
        if out is not None:pairs[f+"/"+g]=out
    counts={k:sum(v["ratio"] is not None and (k=="any" or F(v["ratio"])<F(k))
                  for v in pairs.values()) for k in SLOPES}
    return dict(pairs=pairs,both_strict_reversals=counts)


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--source",type=Path,default=SOURCE)
    ap.add_argument("--out",type=Path)
    args=ap.parse_args()
    ans=run(args.source)
    print(len(ans["pairs"]),ans["both_strict_reversals"])
    for k,v in ans["pairs"].items():
        if k.startswith("H4/") or (v["ratio"] and F(v["ratio"])<2):
            print(k,v["winner"],v["theta"],v["ratio"],float(F(v["ratio"])) if v["ratio"] else "inf")
    if args.out:
        with args.out.open("x",encoding="utf8") as f:
            json.dump(ans,f,separators=(",",":"))
