"""Evaluate disjoint-ID prediction while withholding entire colour sectors."""
from math import comb
from pathlib import Path
import sys
import numpy as np
from features import features,folds,design,LANGUAGE,save
from moments import checks,balanced,risk,averaged

N=30
MAIN=15


def project(X,B,train,test,ridge=0.):
    """Coefficients for all respondent pairs with one factorization."""
    x,y=X[train],B[train]
    mu=y.mean(axis=0)
    if not X.shape[1]:
        return np.tile(mu,(test.sum(),1)),0.,1.
    center=x.mean(axis=0)
    scale=x.std(axis=0)
    assert scale.min()>1.e-10
    u,s,v=np.linalg.svd((x-center)/scale,full_matrices=False)
    assert min(s)>1.e-9*max(s)
    beta=v.T@((s/(s*s+ridge*len(x)))[:,None]*(u.T@(y-mu)))
    a=mu+((X[test]-center)/scale)@beta
    return a,beta[-1].mean()/scale[-1],max(s)/min(s)


def predict(X,B,splits,ridge=0.):
    A=np.empty_like(B)
    seen=np.zeros(len(B))
    details=[]
    for k,tr,te in splits:
        val,coef,condition=project(X,B,tr,te,ridge)
        A[te]=val
        seen[te]+=1
        details.append((coef,condition))
    assert (seen==1).all() and np.isfinite(A).all()
    return A,details


def measure(A,B):
    aa,bb,ab=balanced(A,B,N)
    err=risk(aa,bb,ab,MAIN,N-MAIN)
    assert err.min()>-1.e-13
    full=(A.mean(axis=1)-B.mean(axis=1))**2
    reuse=risk(aa,bb,ab,MAIN,MAIN,True)
    # Across models only training variance and mean fit can affect
    # the first two components. The target variance is a common offset.
    predvar=averaged(aa,MAIN)-A.mean(axis=1)**2
    testvar=averaged(bb,MAIN)-B.mean(axis=1)**2
    cross=-2*(ab[0]-A.mean(axis=1)*B.mean(axis=1))
    np.testing.assert_allclose(err,full+predvar+testvar+cross,rtol=0,atol=2.e-13)
    return dict(mse=err,full=full,reuse=reuse,train_var=predvar,test_var=testvar,
                cross=cross),np.stack([v.mean(axis=1) for v in (aa,bb,ab)])


def aggregate(table,index=slice(None)):
    return {k:float(np.mean(v[index])) for k,v in table.items()}


def primary(raw,out):
    ii,jj,hue,V,F,J,C,B=features(raw)
    splits=list(folds(ii,jj,hue))
    models=design(V,F,J,C)
    metrics={}
    details={}
    stats={}
    pred={}
    overall=[]
    for key,X in models.items():
        A,details[key]=predict(X,B,splits)
        metrics[key],stats[key]=measure(A,B)
        pred[key]=A
        overall.append(dict(model=key,features=X.shape[1],**aggregate(metrics[key])))
    np.testing.assert_allclose(pred["P"],pred["equivalent"],atol=2.e-12,rtol=0)
    print("main",[(r["model"],r["mse"]) for r in overall],flush=True)
    save(out,"models",overall)
    by_sector=[]
    sector=np.full(len(ii),-1)
    for k,tr,te in splits:
        sector[te]=k
        L={key:float(vals["mse"][te].mean()) for key,vals in metrics.items()}
        rec=dict(sector=k,start_deg=k*45,train=int(tr.sum()),test=int(te.sum()),
                 test_colours=len(set(ii[te])|set(jj[te])),
                 V=L["V"],F=L["F"],P=L["P"],gain=L["F"]-L["P"],
                 slope=details["P"][k][0],condition=details["P"][k][1])
        by_sector.append(rec)
    save(out,"sectors",by_sector)
    sizes=[]
    for m in range(2,N-1):
        L={k:risk(*v,m,N-m) for k,v in stats.items()}
        sizes.append(dict(train=m,test=N-m,splits=comb(N,m),V=L["V"],
                          F=L["F"],P=L["P"],gain=L["F"]-L["P"]))
    save(out,"sizes",sizes)
    save(out,"moments",[dict(model=k,quantity=name,disjoint=r[0],one=r[1],same=r[2])
                        for k,v in stats.items()
                        for name,r in zip(("aa","bb","ab"),v)])
    values=[]
    truth=B.mean(axis=1)
    for t,(i,j) in enumerate(zip(ii,jj)):
        f=metrics["F"]["mse"][t]
        p=metrics["P"]["mse"][t]
        values.append(dict(chip_a=i,chip_b=j,sector=int(sector[t]),hue_deg=360*hue[t],
                           target=truth[t],source=J[t]@LANGUAGE,
                           estimate_F=pred["F"][t].mean(),estimate_P=pred["P"][t].mean(),
                           mse_F=f,mse_P=p,gain=f-p))
    save(out,"comparison",values)
    print("sectors",np.round([v["gain"] for v in by_sector],7))
    print("sizes range",min(v["gain"] for v in sizes),max(v["gain"] for v in sizes))
    return ii,jj,hue,V,F,J,C,B,splits,pred


def variants(ii,jj,hue,V,F,J,C,B,splits,pred):
    results=[]
    def run(label,v=V,f=F,w=LANGUAGE,split=splits,lam=0.,extra=None):
        z=np.column_stack((v,f))
        p=J@w if extra is None else extra
        models=[v,z,np.column_stack((z,p))]
        scores=[]
        for X in models:
            A,_=predict(X,B,split,lam)
            loss,_=measure(A,B)
            scores.append(loss["mse"])
        u,a,b=scores
        vals=[(a-b)[te].mean() for k,tr,te in split]
        results.append(dict(case=label,V=u.mean(),F=a.mean(),P=b.mean(),gain=(a-b).mean(),
                            equal_sector=np.mean(vals),sectors=len(vals),positive=sum(t>1.e-12 for t in vals)))
    run("primary")
    run("shift",split=list(folds(ii,jj,hue,phase=.5)))
    for k in (4,12):
        run("blocks"+str(k),split=list(folds(ii,jj,hue,count=k)))
    for label in ("shared","interleaved"):
        run(label,split=list(folds(ii,jj,hue,kind=label)))
    run("four_equal",w=np.full(4,.25))
    for k in range(4):
        run("only_"+"ABCD"[k],w=np.eye(4)[k])
    for key,w in [("English",[0,0,1,1]),("French",[1,1,0,2]),("Greek",[1,1,2,0])]:
        run("omit_"+key,w=np.array(w)/sum(w))
    run("distance",v=V[:,:2])
    run("reduced_F",f=F[:,::2])
    run("rich_F",f=np.column_stack([F,F**2]))
    run("rich_V",v=np.column_stack([V,V[:,0:1]*V[:,2:],V[:,12:15]**3]))
    run("ridge",lam=.01)
    run("separate_inputs",extra=J)
    return results


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    checks()
    out=Path(sys.argv[2])
    out.mkdir(parents=True,exist_ok=True)
    data=primary(Path(sys.argv[1]),out)
    save(out,"variants",variants(*data))
