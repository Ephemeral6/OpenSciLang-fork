"""Average over equality/overlap strata of two unordered pairs without enumerating panels."""
from itertools import combinations
from math import comb
from pathlib import Path
import csv
import sys
import numpy as np
from driver import Board,AREAS,prepare,sources,save,sectors,designs,matrices


def expectations(n,model):
    a,b=matrices(*model)
    pairs=[(1<<i)|(1<<j) for i,j in combinations(range(n),2)]
    shared=np.array([[(x&y).bit_count() for y in pairs] for x in pairs])
    z=[a[shared==j].mean() for j in (0,1,2)]
    w=b[shared==0].mean()
    for m in range(2,n-1):
        count=(comb(m-2,2),2*(m-2),1)
        assert sum(count)==comb(m,2)
        yield sum(v*k for v,k in zip(z,count))/sum(count)-w


def main(raw,prior,out):
    with (prior/"curves.csv").open(encoding="utf8") as f:
        known={(int(r["id"]),int(r["m"])):r for r in csv.DictReader(f)}
    people,V=prepare(*raw)
    board=Board()
    rows=[]
    for g in AREAS:
        src=sources(people,g)
        ed=designs(V,src)
        x,y=board.design(board.inputs(V,src))
        for person in [p for p in people if p.area==g]:
            n=person.n
            A=list(expectations(n,(person.B,ed["base"],ed["plus"],list(sectors()))))
            B=list(expectations(n,(board.W @ person.B,x,y,board.blocks())))
            assert len(A)==len(B)==n-3
            for j,(a,b) in enumerate(zip(A,B)):
                r=known[person.code,j+2]
                errors=[abs(a-float(r["edge"])),abs(b-float(r["ring"]))]
                assert max(errors)<1.e-13
                if j:
                    assert a>A[j-1] and b>B[j-1]
                rows.append(dict(id=person.code,language=person.name,n=n,m=j+2,
                                 edge=a,ring=b,largest_error=max(errors)))
    assert len(rows)==len(known)
    save(out,"expectation",rows)
    print(len(rows),max(r["largest_error"] for r in rows))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main([Path(t) for t in sys.argv[1:4]],Path(sys.argv[4]),Path(sys.argv[5]))
