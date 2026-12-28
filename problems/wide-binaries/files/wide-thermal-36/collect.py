"""Assemble derived outputs and reconstruct combined likelihoods from the saved rows."""
from pathlib import Path
import sys
from shutil import copyfile
import numpy as np

from orbit_data import inputs,rows,write
from thermal import summaries


def values(rows0,k):
    return np.array([float(r[k]) for r in rows0])


def test_product(groups,folder):
    indiv=rows(folder/"individual.csv")
    t=values(indiv,"Gamma")
    combined=rows(folder/"density.csv")
    np.testing.assert_array_equal(t,values(combined,"Gamma"))
    q=rows(folder/"joint.csv")
    table={r["selection"]:r for r in q if r["model"]=="axis"}
    marginal=np.array([values(indiv,f"id{i}") for i in range(1,76)])
    assert np.min(marginal)>=0
    assert max(abs(np.trapz(marginal,t,axis=1)-1.))<1e-9
    err=0.
    for name,idx in groups.items():
        # Rescale each row and multiply directly, rather than summing logs.
        p=np.ones(len(t))
        for i in idx:
            p*=marginal[i-1]
            p/=p.max()
        p/=np.trapz(p,t)
        err=max(err,np.max(abs(p-values(combined,name))))
        assert abs(summaries(p,t)[0]-float(table[name]["median"]))<1e-9
    print(folder.name,"maximum reproduction error per Gamma",err)
    assert err<1e-8


def main(root,main,fine,other,checks,dest):
    dest.mkdir(parents=True,exist_ok=True)
    data,groups=inputs(root)
    results=[]
    ref={}
    for name,path in [("fine",fine),("base",main),("other",other)]:
        test_product(groups,path)
        for r in rows(path/"joint.csv"):
            k=(r["selection"],r["model"])
            v=float(r["median"])
            if name=="fine":
                ref[k]=v
            results.append([name,*r.values(),v-ref[k]])
    write(dest/"joint.csv","run "+" ".join(rows(fine/"joint.csv")[0])+" minus_fine",results)
    results=[r for r in results if r[0]=="base"]
    print("max joint difference base vs fine",max(abs(r[-1]) for r in results))
    t=values(rows(fine/"density.csv"),"Gamma")
    direct=rows(checks/"pointwise.csv")
    factorial=rows(checks/"factorial.csv")
    diffs=[]
    for a in direct:
        key=a["selection"]
        density=values(rows(fine/"density.csv"),key)
        # Integrate tails separately to avoid subtracting two rounded CDFs near 1.
        left=t<=-.2
        right=t>=.50
        tails=np.trapz(density[left],t[left])+np.trapz(density[right],t[right])
        d=float(a["median"])-ref[key,"axis"]
        z=next(v for v in factorial if v["selection"]==key and v["mask"]=="7")
        df=float(z["median"])-ref[key,"axis"]
        print(key,"second proposal and factorial difference",d,df,"mass outside reduced range",tails)
        diffs.append([key,d,df,tails])
    write(dest/"grid.csv","selection pointwise_minus_fine factorial_minus_fine outside",diffs)
    check=rows(checks/"conditional.csv")
    c=np.array([values(check,k) for k in ["implied16","implied50","implied84"]]).T-[.16,.5,.84]
    for key,ids in [("parent",range(1,76)),("v5",groups["v5"]),("st",groups["st"])]:
        ix=np.asarray(ids)-1
        delta=values(rows(checks/"table2.csv"),"difference")[ix]
        print(key,"max CDF errors",np.max(abs(c[ix]),axis=0),"by id",ix[np.argmax(abs(c[ix]),axis=0)]+1)
        print("abs diff from table",np.median(abs(delta)),np.max(abs(delta)),
              sum(abs(delta)<.02),sum(abs(delta)>.05))
    # Keep only the main grid for individual curves and the deletion analysis.
    for k in ["components","individual","density","local_summary","difference","batch","delete"]:
        copyfile(fine/(k+".csv"),dest/(k+".csv"))
    for k in ["table2","synthetic","moments","factorial","attribution","pointwise","conditional"]:
        copyfile(checks/(k+".csv"),dest/(k+".csv"))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
