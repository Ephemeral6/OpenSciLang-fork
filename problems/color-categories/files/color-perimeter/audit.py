"""Small exact assignment check, screening and leave-one-language reruns."""
from itertools import combinations
from pathlib import Path
import sys
import csv
import numpy as np
from frame import (prepare,AREAS,sources,save,Board,donor_groups,evaluate)
from inputs import responses,NAMES,LEFT,RIGHT,screen
from study import matrix_group,option


def direct(board,people,V,archive):
    p,=[p for p in people if p.n==10]
    table=next(t for code,name,t in responses(archive) if code==p.code)
    names=sorted({v for col in table.values() for v in col})
    y=np.array([table[k] for k in NAMES])
    def sheet(ids):
        # Counts on all chips and number of within-person switches.
        fields=y[:,ids]
        a=np.stack([(fields==t).sum(axis=1) for t in names],axis=1)
        s=(fields[LEFT]!=fields[RIGHT]).sum(axis=1)
        J=(((a[LEFT]-a[RIGHT])**2).sum(axis=1)-2*s)/40
        # Traverse the eight outside edges in alternating order.
        h=J[:320].reshape(8,40)
        v=J[320:].reshape(7,40)
        def walk(i,j):
            b,c=(j+1)%40,(j+2)%40
            return (-h[i,j]+h[i,b]-v[i,c]+v[i+1,c]
                    -h[i+2,b]+h[i+2,j]-v[i+1,j]+v[i,j])/8
        return np.array([walk(i,j) for i,j in zip(board.row,board.col)])
    sets=list(combinations(range(10),5))
    x=np.stack([sheet(list(t)) for t in sets],axis=1)
    z=np.stack([sheet(sorted(set(range(10))-set(t))) for t in sets],axis=1)
    assert x.shape==z.shape==(240,252)
    gram=board.moments([p])
    data=board.inputs(V,sources(people,p.area))
    fit=board.design(data)
    splits=board.blocks()
    check=evaluate(board,data,gram,splits)
    result=[]
    for k,X in enumerate(fit):
        D=np.column_stack([np.ones(len(X)),X])
        guess=np.empty_like(x)
        for tr,te in splits:
            guess[te]=D[te]@np.linalg.lstsq(D[tr],x[tr],rcond=None)[0]
        L=((guess-z)**2).mean(axis=1)
        discrepancy=max(abs(L-check[k]))
        assert discrepancy<5.e-13
        result.append(dict(language=p.name,model=("base","plus")[k],assignments=len(sets),
                           mse=L.mean(),formula=check[k].mean(),max_diff=discrepancy))
    return result


def read(out,key):
    with (out/(key+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def stability(board,people,V,out):
    M=matrix_group(board,people)
    splits=board.blocks()
    gain={int(r["code"]):float(r["gain"]) for r in read(out,"languages")}
    drops=[]
    for delete in people:
        partial=[t for t in people if t.code!=delete.code]
        total=[]
        for g,group in donor_groups(partial).items():
            if delete.area==g:
                total.extend([gain[t.code] for t in group])
            else:
                data=board.inputs(V,sources(partial,g))
                a,b=evaluate(board,data,M[g],splits)
                total.extend([(a-b).mean()]*len(group))
        drops.append(dict(omitted=delete.code,language=delete.name,gain=np.mean(total)))
    save(out,"deletions",drops)
    print("omissions",min(r["gain"] for r in drops),max(r["gain"] for r in drops))
    core=Board(inside=True)
    L=matrix_group(core,people)
    rows=[option(core,people,V,L,"inner"+str(s+1),start=s) for s in range(4)]
    keep=screen(people)
    for name,b in (("screen",board),("inner_screen",core)):
        rows.append(option(b,keep,V,matrix_group(b,keep),name))
    print("additional variants",[(r["case"],r["gain"]) for r in rows])
    save(out,"extra",rows)


def run(files,out):
    people,V=prepare(*files)
    b=Board()
    test=direct(b,people,V,files[0])
    print(test,flush=True)
    save(out,"literal",test)
    stability(b,people,V,out)


if __name__=="__main__":
    run([Path(p) for p in sys.argv[1:4]],Path(sys.argv[4]))
