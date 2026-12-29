"""Direct refits on Culina, full leave-one-language sensitivity and
post hoc concentration of positive gains in the highest-scoring edges."""
import csv
from itertools import combinations
from math import comb,sqrt
from pathlib import Path
import sys
import numpy as np
from inputs import (prepare,AREAS,VERT,sources,designs,sectors,save,
                    responses,NAMES,LEFT,RIGHT)
from losses import maps,average_gram,primary_loss
from analysis import gain_models


def read(out,name):
    with (out/(name+".csv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def literal(people,V,archive):
    # Independently count terms and solve each response for all complementary
    # splits of the ten complete WCS speakers in Culina.
    p,=[p for p in people if p.n==10]
    assert p.name=="Culina"
    table=next(x for i,name,x in responses(archive) if i==p.code)
    vocab=sorted(set(y for d in table.values() for y in d))
    mat=np.array([table[key] for key in NAMES])
    def response(ids):
        # Half the sum of squared frequency differences, corrected by
        # subtracting the within-person diagonal before dividing by m(m-1).
        d=mat[:,ids]
        count=np.column_stack([(d==term).sum(axis=1) for term in vocab])
        z=count[LEFT]-count[RIGHT]
        switches=(d[LEFT]!=d[RIGHT]).sum(axis=1)
        return ((z*z).sum(axis=1)/2-switches)/20
    assignments=list(combinations(range(10),5))
    ten=set(range(10))
    train=np.column_stack([response(list(x)) for x in assignments])
    test=np.column_stack([response(sorted(ten-set(x))) for x in assignments])
    assert len(assignments)==252
    folds=list(sectors())
    check=[]
    design=designs(V,sources(people,p.area))
    for name in ("base","plus"):
        X=design[name]
        Z=np.column_stack((np.ones(len(X)),X))
        pred=np.zeros_like(train)
        for tr,te in folds:
            pred[te]=Z[te]@np.linalg.lstsq(Z[tr],train[tr],rcond=None)[0]
        loss=((pred-test)**2).mean(axis=1)
        _,ref,_=primary_loss(list(maps(X,folds)),p)
        error=max(abs(loss-ref))
        assert error<5.e-12
        check.append(dict(language=p.name,model=name,assignments=len(assignments),
                          edges=len(loss),literal=loss.mean(),formula=ref.mean(),max_diff=error))
    return check


def deletions(people,V,out):
    # Target languages in the removed language's own area have unchanged
    # regressors. All other target areas require new donor means and refits.
    tab=read(out,"languages")
    base={int(r["id"]):float(r["gain"]) for r in tab}
    grams={g:average_gram([p for p in people if p.area==g]) for g in AREAS}
    folds=list(sectors())
    answer=[]
    for removed in people:
        pop=[p for p in people if p.code!=removed.code]
        vals={}
        total=0.
        for g in AREAS:
            group=[p for p in pop if p.area==g]
            if g==removed.area:
                vals[g]=np.mean([base[p.code] for p in group])
            else:
                df=sources(pop,g)
                vals[g]=gain_models(V,df,grams[g],folds)[2]
            total+=len(group)*vals[g]
        answer.append(dict(id=removed.code,language=removed.name,
                           gain=total/len(pop),**vals))
    theta=np.array([r["gain"] for r in answer])
    n=len(people)
    counts=sum(comb(p.n,5)*comb(p.n-5,5) for p in people)
    print("total assignments",counts)
    print("deletions",theta.min(),theta.max(),
          "jackknife",sqrt((n-1)*np.mean((theta-theta.mean())**2)))
    save(out,"deletions",answer)


def stress(out):
    diff=np.array([float(r["gain"]) for r in read(out,"edges")])
    rows=[]
    for name,mask in (("all",np.ones(len(diff),dtype=bool)),("H",~VERT),("V",VERT)):
        d=diff[mask]
        ordered=np.sort(d)
        after=np.cumsum(ordered)
        good=after<=0
        k=len(d)-np.flatnonzero(good)[-1]-1 if np.any(good) else len(d)
        frac=np.sort(d)[-min(10,len(d)):].sum()/sum(d)
        assert k>0 and (k==len(d) or ordered[:-k].sum()<=0)
        assert ordered[:len(d)-k+1].sum()>0
        row=dict(group=name,n=len(d),positive=sum(d>1.e-12),
                 gain=d.mean(),top10_net_fraction=frac,
                 excluding_top10=ordered[:-10].mean(),excluding_top10pct=ordered[:-(len(d)//10)].mean(),
                 minimum_adverse_removals=k)
        rows.append(row)
    save(out,"stress",rows)
    print("edge sensitivity",rows)


def run(files,out):
    people,V=prepare(*files)
    test=literal(people,V,files[0])
    print(test,flush=True)
    save(out,"enumeration",test)
    stress(out)
    deletions(people,V,out)


if __name__=="__main__":
    run([Path(t) for t in sys.argv[1:4]],Path(sys.argv[4]))
