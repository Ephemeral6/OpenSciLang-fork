"""Post-score diagnostics. No changes to any criterion, fit or frozen forecast.
Rows are indexed from January 1990 as zero, in increasing order.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from audit import load,rows,features,program,windows,ordinary
from report import ordinary_challenge
from extensions import multi,conditional


def comparison(trials,stage,site):
    log=[trials["H"+str(i)+"_"+stage]["trace"][site] for i in range(1,5)]
    t=np.array([x["i"] for x in log[0]])
    for v in log:
        assert [x["i"] for x in v]==t.tolist()
    m=np.array([[(x["p"]-x["y"])**2 for x in v] for v in log])
    def stats(ok):
        a=m[:,ok].mean(axis=1)
        return dict(n=int(ok.sum()),taught=float((a[0]+a[2])/2),free=float((a[1]+a[3])/2),
            gain=float(1-(a[0]+a[2])/(a[1]+a[3])),pairs=[float(1-a[0]/a[1]),float(1-a[2]/a[3])])
    def omit(k):
        # Omit every window whose 12 past or 6 future rows touch this interval.
        candidates=[]
        for i in range(288,433-k):
            r=stats((t+5<i)|(t-12>=i+k))
            candidates.append((i,r["n"],r["gain"]))
        return dict(minimum=min(candidates,key=lambda r:r[2]),maximum=max(candidates,key=lambda r:r[2]),
            n_positive=sum(z[2]>0 for z in candidates),total=len(candidates))
    both={x["i"] for x in trials["H1_"+stage]["trace"]["B"]}
    return dict(all=stats(t>=0),matched=stats(np.isin(t,list(both))),
        block={str(k):omit(k) for k in (12,24,36)},
        phases=[stats(t%6==j) for j in range(6)],
        year={str(i):stats((t//12+1990)!=i) for i in range(2014,2026)})


def harder(key,kit,other,trial):
    fn=program(key+"_final.py",kit[:240])
    tr=features(windows(kit,0,240),fn)
    val=features(windows(kit,240,288),fn)
    test={"A":features(windows(kit,288,432),fn),"B":features(windows(other,288,432),fn)}
    primary=trial["summary"]["Dev"]["baseline"]
    def clipped(d):
        return {k:float(np.mean((np.maximum(0,p)-d["y"])**2)) for k,p in ordinary(tr,d).items()}
    dev=clipped(val)
    best=min(dev,key=dev.get)
    single=ordinary_challenge(tr,test,None)
    out={"primary":primary,"clipped_choice":best}
    for tag,q in test.items():
        m=clipped(q)
        p=trial["summary"][tag]["mse"]["p"]
        out[tag]=dict(mse=p,clip_fixed=m[primary],clip_selected=m[best],
             clipped_gain=1-p/m[best],one_row=single[tag]["mse"],
             simple_gain=1-p/single[tag]["mse"],clip_hindsight=min(m.values()))
    return out


def pooled(sites):
    v=[]
    for x in sites:
        t,h,f=multi(x,3)
        for i,k in enumerate(t):
            a,b,c,d,e=h[i,-1]
            r=e-h[i,:,4].min()
            if a< -10 and c< -18 and (r>12 or r<2):
                z=f[i,2]
                v.append((1 if r>12 else -1,c-(a+e)/2,z[2]-(z[0]+z[4])/2))
    g,s,j=np.array(v).T
    return dict(negative_start=conditional(-s,g,5,0,True),later=conditional(j,g,5,4))


def matched_wait(x):
    cases=[]
    for i in range(11,len(x)-6):
        a,b,c,d,e=x[i]
        if -19<=a<=-17 and e>0 and (x[i-6:i+1,0]<-10).all() and x[i-7,0]>=-10:
            f=x[i+1:i+7,0]
            y=np.mean(f-np.minimum.accumulate(f))
            cases.append([i,float(a),float(b),float(c),float(e-x[i-11:i+1,4].min()),float(f[0]),float(y)])
    return cases


def main(root,file):
    kit,b=rows(root,0),rows(root,1)
    z=load(file)["trials"]
    return dict(teaching={stage:{s:comparison(z,stage,s) for s in ("A","B")} for stage in ("v1","final")},
        stronger={k:harder(k,kit,b,z[k+"_final"]) for k in ("P1","P2","P3","H1","H2","H3","H4")},
        H2_combined=pooled([kit,b]),H2_after=matched_wait(kit[:240]))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("../../../qbo-disruptions/files"))
    p.add_argument("--file",type=Path,default=Path("results.json"))
    opt=p.parse_args()
    print(json.dumps(main(opt.root,opt.file),indent=1,allow_nan=False))
