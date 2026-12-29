"""Language by language and matrix-based holdouts on the WCS cylinder."""
from pathlib import Path
import sys
import numpy as np
from frame import (prepare,AREAS,sources,save,maps,pair_predictions,averaged,balanced,
                   risk,Board,donor_groups,evaluate)
from rings import pattern

TOL=1.e-12


def calc(board,mapping,sample):
    x=board.items(sample)
    A=pair_predictions(mapping,x.B)
    aa,bb,ab=balanced(A,x.B,x.n)
    return (risk(aa,bb,ab,5,5),np.array([risk(aa,bb,ab,m,2).mean() for m in range(2,9)]))


def controls(board,people,group,mat,V):
    folds=board.blocks()
    data=board.inputs(V,sources(people,group))
    ops=[list(maps(X,folds)) for X in board.design(data)]
    rows,extra,errors=[],[],[]
    for person in people:
        if person.area!=group:
            continue
        (a,az),(b,bz)=[calc(board,op,person) for op in ops]
        errors.append([a,b])
        x=board.items(person)
        overall=x.B.mean(axis=1)
        _,yy,_=balanced(x.B,x.B,x.n)
        zero=averaged(yy,5)
        z=data[-1]
        direct=zero-2*overall*z+z*z
        wrap=np.mean(person.J[:320]*pattern().ravel())
        rows.append(dict(code=person.code,language=person.name,region=group,n=person.n,
                         base=a.mean(),plus=b.mean(),gain=(a-b).mean(),
                         positive_windows=int((a-b>TOL).sum()),
                         zero=zero.mean(),direct=direct.mean(),zero_minus_direct=(zero-direct).mean(),
                         gamma=wrap))
        for m,gain in enumerate(az-bz,2):
            extra.append(dict(code=person.code,region=group,training=m,gain=gain))
    actual=np.array(errors)
    check=evaluate(board,data,mat,folds)
    np.testing.assert_allclose(actual.mean(axis=0),np.array(check),atol=2.e-14,rtol=0)
    return rows,extra,actual


def summary(group,rows):
    selected=[row for row in rows if group=="all" or row["region"]==group]
    head=dict(region=group,languages=len(selected),people=sum(x["n"] for x in selected))
    for key in ("base","plus","gain","zero","direct","zero_minus_direct"):
        head[key]=np.mean([p[key] for p in selected])
    head["relative"]=head["gain"]/head["base"]
    head["better"]=sum(x["gain"]>TOL for x in selected)
    head["direct_better"]=sum(x["zero_minus_direct"]>TOL for x in selected)
    return head


def main_data(board,people,V,G,out):
    languages,train,errors=[],[],[]
    for g in AREAS:
        rows,extra,arr=controls(board,people,g,G[g],V)
        languages.extend(rows)
        train.extend(extra)
        errors.extend(arr)
    save(out,"languages",languages)
    save(out,"training",train)
    groups=[summary(g,languages) for g in (*AREAS,"all")]
    save(out,"regions",groups)
    print("perimeters",groups[-1],flush=True)
    a,b=np.array(errors).transpose(1,0,2)
    win=a-b
    windows=[]
    for i,(r,c) in enumerate(zip(board.row,board.col)):
        windows.append(dict(row="BCDEFGHI"[r],col=c+1,base=a[:,i].mean(),plus=b[:,i].mean(),
                            gain=win[:,i].mean(),positive=int((win[:,i]>TOL).sum())))
    save(out,"windows",windows)
    bands=[]
    for r in board.rows:
        z=board.row==r
        bands.append(dict(first="BCDEFGHI"[r],last="BCDEFGHI"[r+2],base=a[:,z].mean(),
                          plus=b[:,z].mean(),gain=win[:,z].mean(),
                          positive=int((win[:,z].mean(axis=1)>TOL).sum())))
    save(out,"bands",bands)


def matrix_group(board,people):
    return {g:board.moments(pop) for g,pop in donor_groups(people).items()}


def option(board,people,V,G,case,areas=AREAS,shift=0,move=False,start=0,width=4):
    groups=donor_groups(people,areas)
    values=[]
    folds=board.blocks(start,width)
    by_area={g:"" for g in AREAS}
    for g,targets in groups.items():
        data=board.inputs(V,sources(people,g,areas))
        a,b=evaluate(board,data,G[g],folds,shift,move)
        by_area[g]=(a-b).mean()
        values.extend([(a.mean(),b.mean())]*len(targets))
    base,plus=np.mean(values,axis=0)
    return dict(case=case,windows=board.size,languages=len(values),base=base,plus=plus,
                gain=base-plus,relative=(base-plus)/base,**by_area)


def sensitivity(board,people,V,G,out):
    rows=[]
    for s in range(4):
        rows.append(option(board,people,V,G,"origin"+str(s+1),start=s))
    for width in (2,8):
        rows.append(option(board,people,V,G,"width"+str(width),width=width))
    for g in AREAS:
        rows.append(option(board,people,V,G,"omit_"+g,areas=[z for z in AREAS if z!=g]))
    for h,w,inside in ((3,3,True),(2,2,False),(2,3,False),(3,2,False)):
        b=Board(h,w,inside)
        mm=matrix_group(b,people)
        tag="interior" if inside else str(h)+"by"+str(w)
        rows.append(option(b,people,V,mm,tag))
    save(out,"variants",rows)
    rotations=[]
    for move in (False,True):
        for j in range(40):
            row=option(board,people,V,G,"together" if move else "J_only",shift=j,move=move)
            rotations.append(dict(shift=j,**row))
        print(move,rotations[-40]["gain"],max(r["gain"] for r in rotations[-39:]),flush=True)
    save(out,"rotations",rotations)


def run(files,out):
    people,V=prepare(*files)
    board=Board()
    G=matrix_group(board,people)
    main_data(board,people,V,G,out)
    sensitivity(board,people,V,G,out)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    run([Path(q) for q in sys.argv[1:4]],Path(sys.argv[4]))
