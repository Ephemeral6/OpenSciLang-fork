"""Read out a lecturer from responses to untargeted perturbations.
Use this script only after inspection of all programs. No held-out rows are read.
Keep BLAS single-threaded. The two late waves are the prospective comparison.
"""
from pathlib import Path
import sys,math,json,itertools,hashlib
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E

L=E.ORIGINS[:4]
EPS=1.e-10
H=.2
SEED=202612292128
def signs():
    g=np.random.Generator(np.random.PCG64(SEED))
    return g.integers(0,2,size=(32,43,8))*2.-1.
def write(name,obj):
    b=(json.dumps(obj,ensure_ascii=False,allow_nan=False,indent=1)+"\n").encode("utf8")
    p=Path(name)
    if not p.exists():
        with p.open("xb") as f:f.write(b)
    assert p.read_bytes()==b,p
def sample(k,s):
    build=E.get_code(k+"_model"+str(s)+".py")["build"]
    x=E.training(1)
    q=E.training(3)[len(x):,:4]
    v=[]
    for delta in signs():
        def calc(m):
            f=build(x[:,:4].copy(),x[:,4:]+m*H*delta)
            assert len(f)==2
            return np.stack([E.responses(fn,q) for fn in f])
        v.append((calc(1)-calc(-1))/(2*H))
    result=np.stack(v,axis=1).reshape(2,-1)
    assert result.shape==(2,3072) and np.isfinite(result).all()
    return result

def sweep(tags):
    for tag in tags:
        assert tag in E.ORIGINS or tag in E.read("random.json")["groups"]
        values=np.stack([sample(tag,s) for s in [1,3]])
        converted=np.array(values,dtype="<f8")
        with Path("effects-"+tag+".npy").open("wb") as g:
            np.save(g,converted,allow_pickle=False)
        print(tag,hashlib.sha256(converted.tobytes()).hexdigest()[:14],flush=True)

def cos(a,b):
    p,q=np.linalg.norm(a),np.linalg.norm(b)
    return 0. if min(p,q)<=EPS else float(a@b/(p*q))
def lead(u):
    i=int(np.argmax(u))
    return i if all(u[i]>v+EPS for j,v in enumerate(u) if j!=i) else None
def decode(x,r,center):
    c=np.mean(r[4:],axis=0) if center else 0.
    vals=[cos(x-c,k-c) for k in r[:4]]
    top=lead(vals)
    return dict(sim=vals,contrast=[v-(sum(vals)-v)/3 for v in vals],
                first=L[top] if top!=None else None,norm=float(np.linalg.norm(x-c)))
def permute(m):
    n=len(m)
    assert m.shape==(n,3)
    obs=(m[:,0]-m[:,1:].mean(1)).mean()
    def stat(i):
        t=m[np.arange(n),list(i)].mean()
        return 1.5*(t-m.mean())
    rr=[stat(i) for i in itertools.product(range(3),repeat=n)]
    assert abs(rr[0]-obs)<1.e-12
    cols={}
    for j in [1,2]:
        d=m[:,0]-m[:,j]
        vv=[np.mean(d*b) for b in itertools.product((1,-1),repeat=n)]
        cols["G" if j==1 else "F"]=dict(diff=float(vv[0]),tail=int(sum(v>=vv[0]-1.e-12 for v in vv)),total=len(vv))
    return dict(avg=float(obs),tail=int(sum(v>=obs-1.e-12 for v in rr)),total=len(rr),pairs=cols)
def rows(mapping,data,blocks):
    table=[]
    for b in blocks:
        rr={z["arm"]:t for t,z in mapping.items() if z["block"]==b}
        who=[rr[arm] for arm in "TGF"]
        k=mapping[rr["T"]]["mentor"]
        assert {mapping[t]["mentor"] for t in who}=={k}
        scores=[data[t]["contrast"][L.index(k)] for t in who]
        i=lead(scores)
        table.append(dict(block=b,teacher=k,tags=who,scores=scores,guess="TGF"[i] if i!=None else None,
                          closest=[data[t]["first"] for t in who]))
    m=np.array([v["scores"] for v in table])
    return dict(rows=table,identified=sum(r["guess"]=="T" for r in table),
                undecided=sum(r["guess"]==None for r in table),
                source_by_arm={arm:sum(row["closest"][j]==row["teacher"] for row in table) for j,arm in enumerate("TGF")},
                rotation=permute(m))
def checks(r):
    z={}
    for flag in [True,False]:
        data=[decode(x,r,flag)["first"] for x in r]
        z["center" if flag else "plain"]=data
    for j in range(4):
        for flag in [True,False]:
            v=decode(r[j],r,flag)["contrast"][j]
            assert lead([v,v,v])==None
    m=np.column_stack((np.ones(4),np.zeros((4,2))))
    assert permute(m)["tail"]==1 and permute(m)["total"]==81
    assert permute(np.zeros((4,3)))["tail"]==81
    assert lead([1.,1.,0.])==None
    assert lead([0.,1.,0.])==1
    return z
def labels():
    return [(j,k,str(s)+"-"+n) for j,s in enumerate((1,3)) for k,n in enumerate(("main","other"))]
def report():
    # This aggregation reads behavior and assignments only, with no code or card text.
    info=E.read("random.json")["groups"]
    alltags=[*E.ORIGINS,*info.keys()]
    values={t:np.load("effects-"+t+".npy",allow_pickle=False) for t in alltags}
    assert all(v.shape==(2,2,3072) and np.isfinite(v).all() for v in values.values())
    r=np.stack([values[t][1,0] for t in E.ORIGINS])
    out=dict(controls=checks(r),waves={})
    for centered in [True,False]:
        for j,k,s in labels():
            key=s+("-center" if centered else "-plain")
            data={t:decode(v[j,k],r,centered) for t,v in values.items()}
            early=rows(info,data,range(1,5))
            late=rows(info,data,range(5,9))
            out["waves"][key]=dict(data=data,early=early,late=late)
            print(key,early["identified"],late["identified"],late["source_by_arm"],
                  late["rotation"]["tail"],late["rotation"]["avg"])
    write("trace.json",out)
def test():
    a=np.eye(6)
    z=checks(a)
    assert z["center"][:4]==list(L) and z["plain"][:4]==list(L)
    assert z["center"][-2:]==[None,None]
    info=E.read("random.json")["groups"]
    mock={t:decode(a[L.index(rec["mentor"])] if rec["arm"]=="T" else a[4],a,True) for t,rec in info.items()}
    rr=rows(info,mock,range(5,9))
    assert rr["identified"]==4 and rr["rotation"]["tail"]==1
    neg={t:decode(a[0],a,True) for t in info}
    zz=rows(info,neg,range(5,9))
    assert zz["undecided"]==4 and zz["rotation"]["tail"]==81
    print(z,rr["rotation"],zz["rotation"])
if __name__=="__main__":
    if sys.argv[1]=="test":test()
    elif sys.argv[1]=="sweep":sweep(sys.argv[2:])
    elif sys.argv[1]=="report":report()
    else:raise ValueError("test, sweep or report")
