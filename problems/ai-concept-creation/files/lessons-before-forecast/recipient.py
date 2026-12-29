"""Secondary test specified by recipient K5. See recipient.zh.md. Inspect the source first."""
from pathlib import Path
import csv, json, sys, math
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from trial import load, STAGES, predict, Panel
from build import build, starts, stamp

def series(b):
    p,s=b[:,1],b[:,4]
    return np.stack([p,s,p-s,np.sum(b[:,:6]**2,axis=1)/(1600*np.pi)],axis=-1)

def moments(b):
    z=series(b)
    delta=np.diff(z,axis=0)
    valid=(b[:,6:]==1).all(axis=1)
    delta=delta[valid[1:] & valid[:-1]]
    if not valid[-1] or len(delta)<15 and len(b)>15:return None
    assert len(delta)>=14 and (len(b)!=15 or len(delta)==14)
    a=np.cov(delta,rowvar=False,ddof=0)
    h,v=a[0,0]-a[1,1],a[2,3]
    # An equivalent identity checks both the ordering and centering.
    aux=(delta[:,0]-delta[:,1]) @ (delta[:,0]+delta[:,1])/len(delta)
    aux-=delta[:,2].mean()*(delta[:,0]+delta[:,1]).mean()
    assert abs(h-aux)<1.e-9
    return float(h),float(v)

def counterexample():
    def dp(p,s):
        return p-s,(p*p+s*s+450)/(1600*math.pi)
    z0=dp(90.,90.)
    z1=dp(96.,90.)
    ret_p=dp(96.,math.sqrt(2*90**2-96**2))
    ret_d=dp(96.,96.)
    assert abs(ret_p[1]-z0[1])<1e-12 and ret_p[0]>z1[0]>z0[0]
    assert ret_d[0]==z0[0] and ret_d[1]>z1[1]>z0[1]
    # Supply an explicit increasing past to verify both positive windows.
    a=np.zeros((121,8))
    a[:,[0,3]]=15.
    a[:,4]=90.
    a[:,1]=90.+np.linspace(0.,6.,121)**2/6.
    a[:,6:]=1.
    evidence=[moments(a[-length:]) for length in (31,121)]
    assert min(v for pair in evidence for v in pair)>0
    return dict(background=z0,current=z1,P_returns=ret_p,D_returns=ret_d,history_HV=evidence)

def report(rows):
    informative=[r for r in rows if r["included"]]
    n=len(informative)
    def trues(obj):
        return sum(bool(x) for x in obj)
    def tab(p,y):
        t=dict(positive=trues(r[y]>0 for r in informative),negative=trues(r[y]<0 for r in informative),
               zero=trues(r[y]==0 for r in informative),correct=trues(r[p]*r[y]>0 for r in informative),
               led_positive=trues(r[p]>0 and r[y]>0 for r in informative),
               led_negative=trues(r[p]<0 and r[y]<0 for r in informative))
        t["balanced"]=((t["led_positive"]/t["positive"]+t["led_negative"]/t["negative"])/2
                       if t["positive"]*t["negative"] else None)
        return t
    res=dict(blocks=len(rows),n=n)
    for p in ("H","V"):
        out={y:tab(p,y) for y in ("future_H","future_V","larger_move","mean_link")}
        out["guess_zero"]=trues(r[p]==0 for r in informative)
        wins=[0]*4
        for r in informative:
            wins[2*int(r[p]*r["future_V"]>0)+int(r[p]*r["mean_link"]>0)]+=1
        out["joint_00_01_10_11"]=wins
        out["gap"]=(wins[2]-wins[1])/n if n else None
        out["at_least_ten_points"]=10*(wins[2]-wins[1])>=n if n else None
        res[p]=out
    if rows:
        for key in ("q","r"):
            loss={model:float(np.mean([abs(r[key+model]-r[key+"truth"])/r[key+"scale"] for r in rows]))
                  for model in ("main","alt","nocross","plain")}
            for model in ("alt","nocross","plain"):
                loss["changed_"+model]=trues(abs(r[key+"main"]-r[key+model])>1.e-10 for r in rows)
            res[key]=loss
        res["q_alt_m2_max"]=max(abs(r["qalt"]-r["q2"]) for r in rows)
    return res

def compute(stage,suffix=None):
    assert stage in ("dev","D","U") and (stage=="U")==bool(suffix)
    x=build(suffix)
    if stage=="dev":x=x[:8640]
    measures=[load("Z3_"+name,"measure") for name in ("q","r")]
    scale=[Panel(x,m).scale for m in measures]
    main=load("K5_m3","predict")
    without=load("K5_m3","predict")
    unattenuated=load("K5_m3","predict")
    second=load("K5_m2","predict")
    assert "_adjustment" in main.__globals__
    without.__globals__["_adjustment"]=lambda series,ok,step:0.
    unattenuated.__globals__["_adjustment"]=lambda series,ok,step:step
    lo,hi=(15,8640) if stage=="dev" else STAGES[stage]
    rows=[]
    for i in starts(x,lo,hi):
        h=x[:i-5]
        b=x[i:i+15]
        # A truncated early history still qualifies if at least 15 differences are available.
        v=moments(h[-31:]) if len(h)>=16 else None
        r=dict(start=i,time=stamp(i),included=v is not None)
        if v is not None:
            r["H"],r["V"]=v
            r["future_H"],r["future_V"]=moments(b)
            dp,ds,dd,dr=series(b).mean(axis=0)-series(h[-1:])[0]
            r.update(larger_move=float(dp*dp-ds*ds),mean_link=float(dd*dr))
        for k,key in enumerate(("q","r")):
            m=measures[k]
            truth=m(b[:,:6])
            out,alt=predict(main,h,m,k)
            ab,aa=predict(without,h,m,k)
            raw,ra=predict(unattenuated,h,m,k)
            assert aa==alt==ra and abs(ab-out)<=abs(raw-ab)+1.e-10
            r.update({key+s:w for s,w in (("scale",scale[k]),("truth",truth),("main",out),
                                           ("alt",alt),("nocross",ab),("plain",raw))})
            if not k:
                r["q2"]=predict(second,h,m,k)[0]
                assert abs(ab-alt)<1.e-10
        rows.append(r)
    result=dict(example=counterexample(),all=report(rows))
    if stage=="dev":
        for a,b in ((15,7200),(7200,7920),(7920,8640)):
            result[str(a)]=report([r for r in rows if a<=r["start"]<b])
    with Path("recipient-"+stage+".csv").open("w",encoding="ascii",newline="") as f:
        out=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        out.writeheader()
        out.writerows(rows)
    Path("recipient-"+stage+".json").write_text(json.dumps(result,allow_nan=False,indent=1)+"\n",encoding="ascii")
    print(stage,json.dumps(result["all"],allow_nan=False))
if __name__=="__main__":compute(*sys.argv[1:])
