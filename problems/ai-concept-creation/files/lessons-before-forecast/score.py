"""Locked evaluation on the historical and prospective panels.
Read and review all source before running this module or submitting to trial.py.
Usage: python score.py D   or   python score.py U live"""
import csv, itertools, json, sys
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
if str(here) not in sys.path:
    sys.path.insert(0,str(here))
from trial import build, LIVE, END, Panel, METHODS, load, stats, predict, STAGES
from build import stamp

def assign():
    rows=[]
    for source in ("draw-K1.json","draw-K7.json"):
        rows.extend(json.loads(Path(source).read_bytes())["draw"])
    assert len(rows)==6
    for i,a in enumerate(rows):
        assert a["Z"]=="Z"+str(i+1)
        assert a["T"]=="K"+str(2*i+1+a["bit"])
        assert a["G"]=="K"+str(2*i+2-a["bit"])
    return rows

def comparison(G,T):
    G,T=map(lambda v:np.asarray(v,dtype=float),(G,T))
    assert (G>=0).all() and (T>=0).all()
    u=np.divide(G-T,G+T,where=(G+T)>0,out=np.zeros_like(G))
    signs=np.array(list(itertools.product([-1.,1.],repeat=len(u))))
    threshold=u.sum()
    tails=int(((signs@u)>=threshold-1.e-12).sum())
    return dict(G=float(G.mean()),T=float(T.mean()),wins=int((T<G).sum()),
                gain=float(1-T.mean()/G.mean()) if G.mean()>0 else None,
                units=u.tolist(),sum=float(threshold),tail=tails,permutations=len(signs),
                prob=tails/len(signs))

def choice(p):
    I=np.concatenate([p.points(1),p.points(2)])
    y=p.y(I)
    w=np.array([p.ordinary(i) for i in I])
    v=abs(w-y[:,None]).mean(axis=0)/p.scale
    return dict(zip(METHODS,map(float,v))),METHODS[int(np.argmin(v))]

def qcheck(p,r):
    a,b=(d.labels[d.good<7200] for d in (p,r))
    a,b=( (u-u.mean())/u.std() for u in (a,b) )
    gap=float(min(abs(a-b).max(),abs(a+b).max()))
    return dict(correlation=float((a*b).mean()),gap=gap,equivalent=bool(gap<=1.e-8))

def align(a,b,y,pre,post,s):
    d=a-b
    v=post-pre
    rms=float(np.mean(d*d)**.5/s)
    win=abs(a-y)<abs(b-y)
    lose=abs(a-y)>abs(b-y)
    ans=dict(rms=rms,
             projection=(float((d@v)/(d@d)) if rms>=.01 else None))
    for label,mask in (("better",win),("worse",lose),("tie",~(win|lose)),("all",np.ones(len(y),bool))):
        z=dict(n=int(mask.sum()))
        if z["n"]:
            for k,w in (("pre",pre),("post",post)):
                for j,g in (("true",y),("main",a),("alternative",b)):
                    z[k+"_"+j]=float(np.mean(abs(w[mask]-g[mask]))/s)
        ans[label]=z
    return ans

def one(p,group,key,stage,writer):
    I=p.points(stage)
    y=p.y(I)
    z=group["Z"]
    k=int(key=="r")
    dev,method=choice(p)
    raw=np.array([p.ordinary(i) for i in I])
    preds=dict(zip(METHODS,raw.T))
    preds["selected"]=preds[method]
    for role in ("Z","T","G"):
        for v in ([3] if k else [1,2,3]):
            f=load(f"{group[role]}_m{v}","predict")
            ans=np.array([predict(f,p.x[:i-5],p.measure,k) for i in I])
            label=role+str(v)
            preds[label]=ans[:,0]
            if v==3:
                preds[role+"alt"]=ans[:,1]
    if stage=="U":
        fixed=np.loadtxt(f"{z}_fixed.csv",delimiter=",",skiprows=1)
        assert fixed.shape==(20,2) and np.isfinite(fixed).all()
        preds["fixed"]=fixed[(I-LIVE)//15,k]
        preds["fixedClock"]=np.array([p.clock(i,8640) for i in I])
    for j,i in enumerate(I):
        row=dict(Z=z,question=key,start=int(i),utc=stamp(i),true=y[j],sd=p.scale,baseline=method)
        row.update({name:v[j] for name,v in preds.items()})
        writer.writerow(row)
    scores={name:stats(v,y,p.scale) for name,v in preds.items()}
    a,b,c=(scores[name]["standard"] for name in ("Z3","Zalt","selected"))
    out=dict(n=len(I),sd=p.scale,dev=dev,method=method,scores=scores,
             author_test=bool(min(b,c)>0 and a<=.9*min(b,c)))
    if not k:
        out["align"]={r:align(preds["Z3"],preds["Zalt"],y,preds[r+"2"],preds[r+"3"],p.scale) for r in ("T","G")}
    return out

def score(stage,suffix=None):
    assert (stage=="D" and suffix is None) or (stage=="U" and suffix)
    x=build(suffix)
    rows=assign()
    fields=["Z","question","start","utc","true","sd","baseline"]+list(METHODS)+["selected"]
    fields.extend(a+b for a in "ZTG" for b in ["1","2","3","alt"])
    if stage=="U":
        fields.extend(("fixed","fixedClock"))
    out=dict(stage=stage,groups={})
    dest=Path("measures-"+stage+".json")
    def save():
        dest.write_text(json.dumps(out,ensure_ascii=True,allow_nan=False,indent=1)+"\n",encoding="ascii")
    with open("paths-"+stage+".csv","w",newline="",encoding="ascii") as stream:
        writer=csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        for group in rows:
            z=group["Z"]
            print("panel",stage,z,flush=True)
            p,r=[Panel(x,load(z+"_"+k,"measure")) for k in ("q","r")]
            I=p.points(stage)
            out["eligible"]=list(map(int,I))
            out["excluded"]=sorted(set(range(*STAGES[stage],15))-set(map(int,I)))
            if not len(I):
                out["complete"]=False
                save()
                return out
            a=dict(arms=group,relation=qcheck(p,r))
            for key,obj in zip(("q","r"),(p,r)):
                a[key]=one(obj,group,key,stage,writer)
            out["groups"][z]=a
            stream.flush()
    for key in ("q","r"):
        G,T=([v[key]["scores"][r+"3"]["standard"] for v in out["groups"].values()] for r in ("G","T"))
        out[key]=comparison(G,T)
    out["complete"]=True
    if stage=="U":
        d=json.loads(Path("measures-D.json").read_bytes())
        out["author_tests"]={z:all(panel["groups"][z][key]["author_test"] for panel in (d,out) for key in ("q","r")) for z in out["groups"]}
        b=out["r"]
        out["teaching_numeric"]=bool(len(out["eligible"])>=12 and
            all(not g["relation"]["equivalent"] for g in out["groups"].values()) and
            b["prob"]<=.05 and b["G"]>0 and b["T"]<=.9*b["G"] and d["r"]["T"]<d["r"]["G"])
    save()
    return out

if __name__=="__main__":
    res=score(*sys.argv[1:])
    print({k:v for k,v in res.items() if k!="groups"})
