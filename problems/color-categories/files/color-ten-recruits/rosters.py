"""Conditional roster frequencies and reallocations at fixed respondent budget."""
import csv
import io
from itertools import combinations
from math import comb
from pathlib import Path
import subprocess
import sys
from time import monotonic

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-one-split"))
from paired import Board,AREAS,prepare,sources,save,sectors,designs,predicted,TOL
from joint import coeff

FIELDS=("m sets edge ring both near_edge near_ring kept squares none all majority "
        "beat5 tie5 beat8 tie8 best sole mean_edge mean_ring radius").split()


def matrices(Y,base,plus,folds):
    f=predicted(base,Y,folds)
    p=predicted(plus,Y,folds)
    return ((f-p).T @ (f+p))/len(Y),(2*(f-p).T @ Y)/len(Y),f,p


def solve(exe,n,arrays,cap=0,recheck=False):
    q=comb(n,2)
    data=np.stack([a.ravel() for a in arrays],axis=1)
    assert data.shape==(q*q,4) and np.isfinite(data).all()
    s=io.BytesIO()
    s.write(f"{n} {cap}\n".encode())
    np.savetxt(s,data,fmt="%.17g")
    raw=subprocess.run([str(Path(exe).resolve())],input=s.getvalue(),
                       stdout=subprocess.PIPE,check=True).stdout
    rows=[]
    for line in raw.decode("ascii").splitlines():
        parts=line.split()
        assert len(parts)==len(FIELDS)+(comb(10,len(rows)+2)+1 if recheck else 0)
        r={k:(float(v) if k in FIELDS[-3:] else int(v)) for k,v in zip(FIELDS,parts)}
        m,G=r["m"],r["sets"]
        assert m==len(rows)+2 and G==(min(cap,comb(n,10)) if cap else comb(n,10))
        d=comb(10,m)
        size=G*d
        a,b,c=r["edge"],r["ring"],r["both"]
        if recheck:
            hist=list(map(int,parts[len(FIELDS):]))
            assert len(hist)==d+1 and sum(hist)==G and min(hist)>=0
            assert c==sum(g*t for g,t in enumerate(hist))
            assert r["squares"]==sum(g*g*t for g,t in enumerate(hist))
            assert hist[0]==r["none"] and hist[d]==r["all"]
            assert sum(hist[d//2+1:])==r["majority"]
            r["distribution"]=" ".join(map(str,hist))
        assert 0<=c<=min(a,b)<=max(a,b)<=size and a+b-c<=size
        assert r["all"]<=r["majority"]<=G-r["none"]
        assert G*r["squares"]>=c*c and r["squares"]<=d*c
        assert r["sole"]<=r["best"]<=G
        for k in ("5","8"):
            assert r["beat"+k]+r["tie"+k]<=G
            if int(k)==m:
                assert r["tie"+k]==G
        if rows:
            trials=size*m
            old=rows[-1]["both"]*(11-m)
            cur=c*m
            h=r["kept"]
            assert 0<=h<=min(old,cur) and old+cur-h<=trials
            r.update(trials=trials,lost=old-h,new=cur-h)
        else:
            assert r["kept"]==0
            r.update(trials=0,lost=0,new=0)
        r.update(t=10-m,assignments=d,splits=size)
        rows.append(r)
    assert len(rows)==7
    assert sum(t["best"] for t in rows)>=rows[0]["sets"]
    assert sum(t["sole"] for t in rows)<=rows[0]["sets"]
    return rows


def tasks(people,V,origin):
    board=Board()
    for g in AREAS:
        src=sources(people,g)
        ed=designs(V,src)
        a,b=board.design(board.inputs(V,src))
        for who in [p for p in people if p.area==g]:
            yield who,((who.B,ed["base"],ed["plus"],list(sectors(start=origin-1))),
                       (board.W @ who.B,a,b,board.blocks(start=origin-1)))


def main(raw,exe,out,origin,only,recheck=False):
    clock=monotonic()
    rows=[]
    people,V=prepare(*raw)
    assert origin in (1,2,3,4)
    for who,models in tasks(people,V,origin):
        if only and who.code not in only:
            continue
        n=who.n
        e,b,f,p=matrices(*models[0])
        u,v,w,q=matrices(*models[1])
        ef=coeff(n,models[0][0],f,p)
        uf=coeff(n,models[1][0],w,q)
        entries=solve(exe,n,(e,u,b,v),recheck=recheck)
        for r in entries:
            m=r["m"]
            for label,(a1,b1,c1) in (("edge",ef),("ring",uf)):
                gap=r["mean_"+label]-(a1+b1/m+c1/(m*(m-1)))
                assert abs(gap)<1.e-13,(who.code,label,gap)
                r["error_"+label]=gap
            rows.append(dict(origin=origin,id=who.code,language=who.name,
                             area=who.area,n=n,**r))
        save(out,("hist" if recheck else "origin")+str(origin),rows)
        print(origin,who.code,n,len(rows),round(monotonic()-clock,2),flush=True)
    if not only:
        assert len(rows)==79*7
        print("splits",sum(t["splits"] for t in rows),"moves",sum(t["trials"] for t in rows))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    recheck="--recheck" in sys.argv[7:]
    if recheck:
        sys.argv.remove("--recheck")
    main([Path(s) for s in sys.argv[1:4]],sys.argv[4],Path(sys.argv[5]),int(sys.argv[6]),
         set(map(int,sys.argv[7:])),recheck)
