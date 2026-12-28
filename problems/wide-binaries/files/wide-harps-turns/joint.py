"""Replace individual marginals in the fixed pilot products, holding other pairs fixed."""
import argparse
from pathlib import Path
import numpy as np
from collect import named
from paired import BASE,SHIFTS,MOVES,rows,write
from pilot32 import groups,contrast
from empirical import summary,smooth,multiply

PARENT=BASE/"wide-harps-32"
MAIN=.0025
STEP=.001
DIAG=(0.,.001,MAIN,.005,.010)


def grid(name):
    t=rows(PARENT/(name+".csv"))
    return np.array([[float(v["Gamma"]),*[float(v[f"id{i}"]) for i in range(1,33)]]
                     for v in t]).T


def read_hist(out):
    a=rows(out/"hist.csv")
    x=np.array([float(u["left"]) for u in a])+STEP/2
    hist={k:np.array([int(u[k]) for u in a]) for k in a[0] if k!="left"}
    archive=grid("archive_pdf")
    calculated=grid("marginals")
    np.testing.assert_allclose(x,archive[0],atol=1e-12,rtol=0)
    curves={"archive":archive[1:],"integral":np.array(
        [np.interp(x,calculated[0],p) for p in calculated[1:]])}
    return x,hist,curves


def evaluate(x,d,selection,replace):
    ids=groups()[selection]
    y=d.copy()
    for i,v in replace.items():
        assert i in ids
        y[i-1]=v
    u=multiply(y,ids)
    if u is None:
        return [0,"","","",""],None
    q=summary(x,STEP,u)
    return [1,q[0],q[3],q[4],q[7]],u/np.trapz(u,x)


def main(out,reps):
    x,hist,curves=read_hist(out)
    fixed=[]
    combos=[]
    details=[]
    delta=[]
    diagnostics=[]
    for source,d in curves.items():
        for name in ("high","low","low_no24"):
            r,u=evaluate(x,d,name,{})
            fixed.append([source,name,*r])
        for k in range(reps):
            for method in MOVES:
                for width in DIAG:
                    a={i:{s:smooth(hist[named(i,k,method,s)][None,:],STEP,width)[0]/STEP
                          for s in SHIFTS} for i in (17,22,1)}
                    for s in SHIFTS:
                        prefix=[source,k,method,s]
                        r,h=evaluate(x,d,"high",{17:a[17][s],22:a[22][s]})
                        diagnostics.append([*prefix,width,*r])
                        if width!=MAIN:
                            continue
                        details.append([*prefix,"high","17 22",*r])
                        for i in (17,22):
                            one,_=evaluate(x,d,"high",{i:a[i][s]})
                            details.append([*prefix,"high",i,*one])
                        for other in SHIFTS:
                            pair,_=evaluate(x,d,"high",{17:a[17][s],22:a[22][other]})
                            if other==s:
                                assert pair==r
                            combos.append([*prefix,other,*pair])
                        for subset in ("low","low_no24"):
                            low,u=evaluate(x,d,subset,{1:a[1][s]})
                            details.append([*prefix,subset,1,*low])
                            result=[0,"","","",""]
                            if h is not None and u is not None:
                                z=contrast(u,h,x)
                                result=[1,z[0],z[3],z[4],z[7]]
                            delta.append([*prefix,subset,*result])
    labels="source rep move translation "
    metrics=" defined median q16 q84 probability_below_zero"
    write(out/"fixed.csv","source group"+metrics,fixed)
    write(out/"products.csv",labels+"group replaced"+metrics,details)
    write(out/"cross.csv","source rep move angle17 angle22"+metrics,combos)
    write(out/"smoothing.csv",labels+"width"+metrics,diagnostics)
    write(out/"differences.csv",labels+"low_subset"+metrics,delta)
    for data in (fixed,details,combos,diagnostics,delta):
        print(len(data),"undefined",sum(r[-5]==0 for r in data))
    for method in MOVES:
        for source in curves:
            y=[r for r in combos if r[0]==source and r[2]==method]
            v=[r[-4] for r in y if r[-5]]
            if v:
                print(method,source,len(y),len(v),np.percentile(v,[0,50,100]))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("out",type=Path)
    p.add_argument("--reps",type=int,default=8)
    main(**vars(p.parse_args()))
