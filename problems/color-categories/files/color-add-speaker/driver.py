"""Count wins and one-person transitions for fixed-size WCS test panels."""
from itertools import combinations
from math import comb
from pathlib import Path
import csv
import io
import sys
import subprocess
from time import monotonic
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"color-one-split"))
from paired import Board,AREAS,prepare,sources,save,sectors,designs,predicted,TOL


def matrices(Y,base,plus,folds):
    f=predicted(base,Y,folds)
    p=predicted(plus,Y,folds)
    return ((f-p).T @ (f+p))/len(Y),(2*(f-p).T @ Y)/len(Y)


def solve(exe,n,t,arrays,limit=0):
    a,u,b,v=arrays
    data=np.stack([a.ravel(),u.ravel(),b.ravel(),v.ravel()],axis=1)
    assert data.shape==(comb(n,2)**2,4) and np.isfinite(data).all()
    s=io.BytesIO()
    s.write(f"{n} {t} {limit}\n".encode())
    np.savetxt(s,data,fmt="%.17g")
    raw=subprocess.run([str(Path(exe).resolve())],input=s.getvalue(),
                       stdout=subprocess.PIPE,check=True).stdout
    out=[]
    for line in raw.decode("ascii").splitlines():
        m,k,e,u,g,ce,cu,hold=map(int,line.split())
        assert m==len(out)+2 and k==(limit if 0<limit<comb(n,t) else comb(n,t))
        total=k*comb(n-t,m)
        assert 0<=g<=min(e,u) and max(e,u)<=total and e+u-g<=total
        assert 0<=ce<=total and 0<=cu<=total
        entry=dict(m=m,tests=k,splits=total,edge=e,ring=u,both=g,
                   near_edge=ce,near_ring=cu,retained=hold)
        if out:
            old=out[-1]
            source=old["both"]*(n-t-m+1)
            target=g*m
            trials=total*m
            assert 0<=hold<=min(source,target)
            assert source+target-hold<=trials
            entry.update(trials=trials,lost=source-hold,new=target-hold)
        else:
            assert hold==0
            entry.update(trials=0,lost=0,new=0)
        out.append(entry)
    assert len(out)==n-t-1
    return out


def reversed_pairs(n, arrays):
    # Reverse speaker numbering before using the alternate blocking kernel.
    ids=list(combinations(range(n),2))
    index={p:i for i,p in enumerate(ids)}
    z=np.array([index[n-1-j,n-1-i] for i,j in ids],dtype=int)
    assert np.array_equal(z[z],np.arange(len(z)))
    return tuple(a[np.ix_(z,z)] for a in arrays)


def compute(raw,exe,out,t,only,reverse=False):
    start=monotonic()
    people,V=prepare(*raw)
    board=Board()
    rows=[]
    for g in AREAS:
        src=sources(people,g)
        ed=designs(V,src)
        z1,z2=board.design(board.inputs(V,src))
        for person in [x for x in people if x.area==g]:
            n=person.n
            code=person.code
            if only and code not in only:
                continue
            e,b=matrices(person.B,ed["base"],ed["plus"],list(sectors()))
            u,v=matrices(board.W @ person.B,z1,z2,board.blocks())
            scale=max(np.max(np.abs(e)),np.max(np.abs(u)))+max(np.max(np.abs(b)),np.max(np.abs(v)))
            assert scale<1
            tables=(e,u,b,v)
            if reverse:
                tables=reversed_pairs(n,tables)
            campaigns=solve(exe,n,t,tables)
            for line in campaigns:
                rows.append(dict(id=code,language=person.name,area=person.area,n=n,t=t,**line))
            # Save only language aggregates, even for the intermediate output.
            save(out,"t"+str(t),rows)
            print("t",t,code,person.name,n,len(rows),round(monotonic()-start,1),flush=True)
    if not only:
        assert len(rows)==sum(p.n-t-1 for p in people)
        print("total",(sum(r["splits"] for r in rows),sum(r["trials"] for r in rows)))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    reverse="--reverse" in sys.argv[7:]
    if reverse:
        sys.argv.remove("--reverse")
    compute([Path(t) for t in sys.argv[1:4]],Path(sys.argv[4]),Path(sys.argv[5]),
            int(sys.argv[6]),set(map(int,sys.argv[7:])),reverse)
