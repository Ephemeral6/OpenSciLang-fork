"""Can agreement on old questions hide information about questions not yet proposed?
See protocol.zh.md. Read archived measurement and forecast programs first."""
from pathlib import Path
import csv,json,math,sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from trial import build,starts,load,predict

GROUPS=((0,8),(1,9),(2,5,7),(3,4,6),(10,),(11,))
NAMES=tuple(f"Z{i}_{k}" for i in range(1,7) for k in ("q","r"))
UNITS=np.ones(12)
UNITS[7]=800*np.pi
TASKS=tuple(f"X{i}_w{j}" for j in (1,2) for i in range(1,7))
SPANS={"train":(4320,8640,None),"D2":(10140,10320,"bridge"),"U2":(10440,10620,"final")}

def data(part):
    lo,hi,suffix=SPANS[part]
    x=build(suffix)[:hi]
    return x,starts(x,lo,hi)

def write(name,out):
    Path(name+".json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")

def transform(a):
    # Convert each duplicate set to its mean and an orthonormal complement.
    means=[]
    contrasts=[]
    z=a.copy()
    for g in GROUPS:
        vals=a[list(g)]
        z[list(g)]=vals.mean()
        means.append(vals.mean())
        for j in range(1,len(g)):
            contrasts.append((vals[:j].sum()-j*vals[j])/np.sqrt(j*(j+1.)))
    assert np.isclose(np.linalg.norm(a-z),np.linalg.norm(contrasts),rtol=1.e-10,atol=1.e-10)
    return np.array(means),np.array(contrasts),z

def store(part):
    x,idx=data(part)
    old=[load(t,"measure") for t in NAMES]
    programs=[[load(t[:2]+"_m"+str(version),"predict") for t in NAMES] for version in (1,2,3)]
    needed=sorted(set(idx)|{i-1440 for i in idx})
    # Do not use future old answers for the later decoder.
    with Path("original-"+part+".csv").open("w",encoding="ascii",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["minute"]+[f"{label}_{version}" for version in (1,2,3) for label in NAMES])
        for k,i in enumerate(needed):
            if k%100==0:print(part,k,len(needed),flush=True)
            forecasts=[predict(p,x[:i-5],m,j%2)[0]
                       for version in programs for j,(p,m) in enumerate(zip(version,old))]
            writer.writerow([i,*forecasts])
    print("Rows",len(needed),"eligible targets",len(idx))

def restore(part):
    with Path("original-"+part+".csv").open(encoding="ascii") as f:
        rows=list(csv.reader(f))
    assert len(rows[0])==37
    return {int(r[0]):np.array([float(v) for v in r[1:]]).reshape(3,12)/UNITS for r in rows[1:]}

def truth(x,measures,i):
    b=x[i:i+15,:6].copy()
    b.flags.writeable=False
    y=np.array([float(m(b)) for m in measures])/UNITS
    for g in GROUPS:
        assert np.allclose(y[list(g)],y[g[0]],rtol=1.e-13,atol=1.e-10)
        y[list(g)]=y[g[0]]
    return y

def old_score(part):
    x,idx=data(part)
    archive=restore(part)
    measures=[load(name,"measure") for name in NAMES]
    scale=np.std([truth(x,measures,i) for i in starts(x,0,7200)],axis=0)
    out={"n":len(idx),"sd":scale.tolist(),"panels":{}}
    if idx:
        for version in range(3):
            rows=[]
            for i in idx:
                y=truth(x,measures,i)/scale
                a=archive[i][version]/scale
                means,d,merged=transform(a)
                old=abs(a-y).mean()
                avg=abs(merged-y).mean()
                before=np.mean((a-y)**2)
                after=np.mean((merged-y)**2)
                amount=d@d/12
                assert avg<=old+1.e-11 and math.isclose(before-after,amount,rel_tol=1.e-9,abs_tol=1.e-10)
                rows.append([old,avg,before,after,amount])
            arr=np.asarray(rows)
            result=dict(zip(("absolute","merged","square","merged_square","dispersion"),arr.mean(0).tolist()))
            result["improve"]=int(np.sum(arr[:,0]>arr[:,1]+1.e-11))
            out["panels"][str(version+1)]=result
    write("old-"+part,out)
    print(part,out["panels"])

def new_quantity(m,b):
    a=b[:,:6].copy()
    assert a.shape==(15,6)
    a.flags.writeable=False
    v=float(m(a))
    if not math.isfinite(v):raise ValueError("non-finite measurement")
    return v

def features(x,i,m):
    h=x[:i-5]
    t=h[-15:]
    v=t[:,:6]
    latest=new_quantity(m,t)
    prev=np.mean([new_quantity(m,h[-15*(j+1):-15*j]) for j in range(1,5)])
    phase=new_quantity(m,h[i-1440:i-1425])
    assert len(h)==i-5
    theta=2*np.pi*i/1440
    return np.r_[latest,prev,phase,np.sin(theta),np.cos(theta),
                 v.mean(0),v[-1],v[-1]-v[0],v.std(0),t[:,6:].mean(0)]

def ridge(A,y,B):
    center=A.mean(0)
    sd=A.std(0)
    sd=np.where(sd>1.e-12,sd,1.)
    X=(A-center)/sd
    weight=np.linalg.solve(X.T@X+.1*len(X)*np.eye(X.shape[1]),X.T@(y-y.mean()))
    return y.mean()+(B-center)/sd@weight

def describe(x,I,m,bank):
    common=np.array([features(x,i,m) for i in I])
    history={}
    for v in range(3):
        p=np.array([transform(bank[i][v])[:2] for i in I])
        lag=np.array([transform(bank[i-1440][v])[1] for i in I])
        base=np.column_stack((common,p[:,0,:]))
        history[str(v+1)]={"M":base,"H":np.column_stack((base,p[:,1,:])),
                           "L":np.column_stack((base,lag)),"raw":common}
    return history

def summarize(tasks,v,n):
    errors={k:np.asarray([task[v]["loss"][k] for task in tasks]) for k in ("M","H","L","raw","last")}
    avg={k:float(a.mean()) for k,a in errors.items()}
    count=int(sum(errors["H"]<errors["M"]))
    omit=[float(np.delete(errors["M"]-errors["H"],j).mean()) for j in range(6)]
    flag=(min(avg["M"],avg["L"])>0 and avg["H"]<=.95*min(avg["M"],avg["L"]) and count>=4)
    return dict(means=avg,won=count,omit_M_minus_H=omit,meets=bool(flag) if n>=8 else None)

def read(part):
    assert part in ("D2","U2")
    x,I=data("train")
    z,J=data(part)
    bank,additional=restore("train"),restore(part)
    assert np.array_equal(x,z[:len(x)])
    out=dict(n_fit=len(I),n=len(J),tasks={},means={})
    rows=[]
    if J:
        for name in TASKS:
            m=load(name,"measure")
            scale=float(np.std([new_quantity(m,x[i:i+15]) for i in starts(x,0,7200)]))
            assert scale>1.e-6
            a=describe(x,I,m,bank)
            b=describe(z,J,m,additional)
            y=np.array([new_quantity(m,x[i:i+15]) for i in I])
            target=np.array([new_quantity(m,z[i:i+15]) for i in J])
            out["tasks"][name]={"scale":scale}
            for version in a:
                predictions={k:ridge(A,y,b[version][k]) for k,A in a[version].items()}
                predictions["last"]=b[version]["raw"][:,0]
                loss={k:float(np.mean(abs(pred-target))/scale) for k,pred in predictions.items()}
                out["tasks"][name][version]=dict(loss=loss)
                for idx,i in enumerate(J):
                    rows.append([name,version,i,scale,target[idx],*[pred[idx] for pred in predictions.values()]])
        for w in ("w1","w2"):
            out["means"][w]={}
            for version in ("1","2","3"):
                items=[v for k,v in out["tasks"].items() if k.endswith(w)]
                out["means"][w][version]=summarize(items,version,len(J))
        print("Main",out["means"]["w2"]["3"])
    with Path("read-"+part+".csv").open("w",encoding="ascii",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["tag","version","minute","sd","observed","M","H","L","raw","last"])
        writer.writerows(rows)
    write("read-"+part,out)

def controls():
    a=np.arange(12,dtype=float)
    y=a.copy()
    for g in GROUPS:y[list(g)]=a[g[0]]
    m,e,q=transform(y)
    assert not e.any()
    a=y.copy()
    a[0]+=2.
    a[8]-=2.
    _,d,r=transform(a)
    assert np.allclose(r,y) and math.isclose(d@d,8.)
    constant=np.ones((20,2))
    assert np.allclose(ridge(constant,np.arange(20),constant),9.5)
    s=np.linspace(-1,1,20)
    v=ridge(s[:,None],s,s[:,None])
    assert np.allclose(v,s/1.1)
    print("Four deterministic controls passed")

if __name__=="__main__":
    mode=sys.argv[1]
    if mode=="controls":controls()
    elif mode=="store":store(sys.argv[2])
    elif mode=="old":old_score(sys.argv[2])
    elif mode=="read":read(sys.argv[2])
    else:raise ValueError("unknown operation")
