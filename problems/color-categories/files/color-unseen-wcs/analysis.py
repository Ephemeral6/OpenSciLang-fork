"""WCS. Primary screen, per-language results, second moments and controls."""
from pathlib import Path
import sys
import numpy as np
from inputs import (prepare,checks,AREAS,VERT,NAMES,PAIRS,sources,designs,
                    sectors,save,screen)
from losses import maps,primary_loss,average_gram,score,validate

TOL=1.e-12


def summarize(group,their,score_rows,gains):
    raw=[r for r in score_rows if r["area"]==group or group=="all"]
    assert len(raw)==len(their)==gains.shape[0]
    a=dict(area=group,languages=len(raw),speakers=sum(p.n for p in their),
           responses=320*sum(p.n for p in their))
    for k in ("intercept","visual","base","plus","gain","same_gain","full_gain"):
        a[k]=np.mean([row[k] for row in raw])
    a["relative"]=a["gain"]/a["base"]
    a["positive"]=sum(row["gain"]>TOL for row in raw)
    a["horizontal"]=gains[:,~VERT].mean()
    a["vertical"]=gains[:,VERT].mean()
    return a


def run_main(people,V,out):
    folds=list(sectors())
    stored={}
    by_region=[]
    results=[]
    counts=[]
    differences=[]
    for group in AREAS:
        targets=[p for p in people if p.area==group]
        component=designs(V,sources(people,group))
        ops={k:list(maps(Z,folds)) for k,Z in component.items()}
        grp=average_gram(targets)
        stored[group]=grp
        raw=[]
        for p in targets:
            values={name:primary_loss(op,p) for name,op in ops.items()}
            np.testing.assert_allclose(values["plus"][0],values["cross"][0],atol=2.e-12,rtol=0)
            tab={name:v[2]["mse"] for name,v in values.items() if name!="cross"}
            f,a=values["base"],values["plus"]
            delta=f[1]-a[1]
            row=dict(id=p.code,language=p.name,area=group,speakers=p.n,
                     **tab,gain=delta.mean(),same_gain=f[2]["same"]-a[2]["same"],
                     full_gain=f[2]["full"]-a[2]["full"],
                     horizontal=delta[~VERT].mean(),vertical=delta[VERT].mean(),
                     better_edges=int((delta>TOL).sum()))
            results.append(row)
            for m in range(2,9):
                key="train"+str(m)
                counts.append(dict(id=p.code,area=group,training=m,
                                   gain=f[2][key]-a[2][key]))
            raw.append([f[1],a[1]])
            differences.append(delta)
        arr=np.array(raw)
        for j,key in enumerate(("base","plus")):
            direct=arr[:,j].mean(axis=0)
            indirect=score(ops[key],grp)
            np.testing.assert_allclose(direct,indirect,atol=1.e-13,rtol=0)
        by_region.append(summarize(group,targets,results,arr[:,0]-arr[:,1]))
        print(group,by_region[-1]["gain"],by_region[-1]["positive"],flush=True)
    delta=np.array(differences)
    by_region.append(summarize("all",people,results,delta))
    print("all",by_region[-1],flush=True)
    save(out,"languages",results)
    save(out,"regions",by_region)
    save(out,"training",counts)
    edges=[dict(first=NAMES[i],second=NAMES[j],kind=k,
                gain=delta[:,p].mean(),positive=int((delta[:,p]>TOL).sum()))
           for p,(i,j,k) in enumerate(PAIRS)]
    save(out,"edges",edges)
    summary=[]
    for m in range(2,9):
        grouped={g:[z["gain"] for z in counts if z["area"]==g and z["training"]==m] for g in AREAS}
        vals=np.concatenate(list(grouped.values()))
        summary.append(dict(train=m,overall=vals.mean(),positive=int((vals>TOL).sum()),
                            **{g:np.mean(v) for g,v in grouped.items()}))
    save(out,"sizes",summary)
    return stored


def gain_models(V,src,gram,folds,shift=0,move_f=False):
    d=designs(V,src,shift,move_f)
    f,p=[score(maps(d[key],folds),gram) for key in ("base","plus")]
    return f.mean(),p.mean(),(f-p).mean()


def collapse(case,group_data,weight):
    gm=np.array(list(group_data.values()))
    w=np.array([weight[g] for g in group_data])
    b,p,d=np.average(gm,axis=0,weights=w)
    return dict(case=case,targets=sum(w),base=b,plus=p,gain=d,equal_areas=gm[:,2].mean(),
                **{g:(group_data[g][-1] if g in group_data else "") for g in AREAS})


def alternative(people,V,stored,out):
    def sizes(pop):
        return {g:sum(p.area==g for p in pop) for g in AREAS}
    weights=sizes(people)
    src={g:sources(people,g) for g in AREAS}
    variants=[]
    def run(key,folds,groups=AREAS,pop=people,mom=stored,equal=False):
        metrics={g:gain_models(V,sources(pop,g,groups,equal),mom[g],folds) for g in groups}
        variants.append(collapse(key,metrics,sizes(pop)))
    for start in range(4):
        run("origin"+str(1+start),list(sectors(start)))
    for length in (2,8):
        run("width"+str(length),list(sectors(regions=40//length)))
    folds=list(sectors())
    run("equal_foreign_languages",folds,equal=True)
    for g in AREAS:
        run("omit_"+g,folds,[k for k in AREAS if k!=g])
    limited=screen(people)
    matrices={g:average_gram([p for p in limited if p.area==g]) for g in AREAS}
    run("screen",folds,pop=limited,mom=matrices)
    save(out,"variants",variants)
    routes=[]
    for g in AREAS:
        for h in AREAS:
            if h==g:
                continue
            single=sources(people,g,[h])
            base,plus,d=gain_models(V,single,stored[g],folds)
            routes.append(dict(target=g,source=h,base=base,plus=plus,gain=d))
    save(out,"single",routes)
    rotations=[]
    for move in (False,True):
        for shift in range(40):
            results={g:gain_models(V,src[g],stored[g],folds,shift,move) for g in AREAS}
            row=collapse("together" if move else "J_only",results,weights)
            rotations.append(dict(shift=shift,**row))
        a=rotations[-40:]
        print(a[0]["case"],a[0]["gain"],max(r["gain"] for r in a[1:]),flush=True)
    save(out,"rotations",rotations)


def run(raw,out):
    validate()
    checks()
    people,V=prepare(*raw)
    mom=run_main(people,V,out)
    alternative(people,V,mom,out)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    run([Path(p) for p in sys.argv[1:4]],Path(sys.argv[4]))
