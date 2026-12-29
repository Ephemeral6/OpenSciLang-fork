"""Behavioral probes after reading lesson texts. See response-plan.zh.md.
Only uses training responses and the input columns of B. No outcome from B.
Inspect all participant code before use. Set BLAS threads to one."""
import json,sys,time
from pathlib import Path
import numpy as np
import experiment as E

FREQ=np.array([.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857])
T=(np.log(FREQ)-np.log(FREQ).mean())/np.log(FREQ).std()
R=E.ORIGINS
NAMES=("repeat","bend")
AUTHORS=(("R1","R3"),("R2","R4"))

def setting():
    data=E.training(3)
    b=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
    x=data[:,:4]
    ix,query=[],[]
    for k in np.unique(x[:,2:],axis=0):
        g=np.where((x[:,2:]==k).all(axis=1))[0]
        z=b[(b[:,2:]==k).all(axis=1)]
        if len(g)==3 and len(z)==1:
            assert len(np.unique(x[g,0]))==3 and z[0,0]>max(x[g,0])
            ix.append(g[np.argsort(x[g,0])])
            query.append(z[0])
    ix=np.array(ix)
    assert ix.shape==(14,3)
    u=np.log(x[ix,0])
    c=np.column_stack((u[:,2]-u[:,1],u[:,0]-u[:,2],u[:,1]-u[:,0]))/(u[:,2]-u[:,0])[:,None]
    assert np.allclose(c.sum(1),0) and np.allclose((u*c).sum(1),0)
    return x,data[:,4:],ix,np.array(query),c

def probes(fn,y,ix,c):
    # fn takes a full response matrix, returns shape (2,14,8).
    raw=fn(y)
    assert raw.shape==(2,14,8)
    repeat=[]
    g=np.arange(len(ix))
    for shift in range(6):
        j=1+(g+shift)%6
        for h in (-1.,-.5,.5,1.):
            single=[]
            full=np.zeros_like(y)
            for rank in range(3):
                perturb=np.zeros_like(y)
                perturb[ix[:,rank],j]=h
                single.append(fn(y+perturb)-raw)
                full+=perturb
            z=(fn(y+full)-raw-sum(single))/h
            v=z[:,g,j]-.5*(z[:,g,j-1]+z[:,g,j+1])
            repeat.append(v)
    bend=[]
    for held in g:
        delta=np.zeros_like(y)
        delta[ix]=c[:,:,None]*T
        delta[ix[held]]=0.
        for h in (.12,.30):
            z=fn(y+h*delta)-fn(y-h*delta)
            bend.append(z[:,held]@T/(16*h))
    scores=np.array(repeat).mean(axis=(0,2)),np.mean(bend,axis=0)
    assert np.isfinite(scores).all()
    return dict(repeat=scores[0].tolist(),bend=scores[1].tolist(),
                repeat_blocks=np.array(repeat).tolist(),bend_blocks=np.array(bend).tolist())

def controls():
    x,y,ix,q,c=setting()
    def examples(a):
        med=np.median(a[ix],axis=1)
        slopes=a[ix]@T/8
        avg=np.mean((slopes*c).sum(axis=1)/(c*c).sum(axis=1))
        return np.array([med,a[ix].mean(axis=1)+avg*T])
    pos=probes(examples,np.zeros_like(y),ix,c)
    neg=probes(lambda a:np.stack([a[ix[:,0]],a[ix].mean(axis=1)]),y,ix,c)
    for k,target in zip(NAMES,([1.,0.],[0.,13/14])):
        np.testing.assert_allclose(pos[k],target,atol=1.e-11)
        np.testing.assert_allclose(neg[k],[0.,0.],atol=1.e-11)
    return {label:{k:p[k] for k in NAMES} for label,p in (("positive",pos),("negative",neg))}

def signals(tag):
    x,y,ix,q,c=setting()
    factory=E.get_code(tag+"_model3.py")["build"]
    def fit(a):
        methods=factory(x.copy(),a.copy())
        return np.array([E.responses(m,q) for m in methods])
    return probes(fit,y,ix,c)

def verdict(data):
    flags={}
    for m,teachers in zip(NAMES,AUTHORS):
        reference=max(data[t][m][0] for t in R if t not in teachers)
        flags[m]=all(data[t][m][0]>max(0.,data[t][m][1],reference)+1.e-6 for t in teachers)
    return flags

def run(tags):
    result={"controls":controls(),"responses":{}}
    for t in tags:
        tic=time.perf_counter()
        r=signals(t)
        result["responses"][t]=r
        print(t,r["repeat"],r["bend"],"s",round(time.perf_counter()-tic,1),flush=True)
    if set(R)<=set(tags):
        result["recognition"]=verdict(result["responses"])
        print(result["recognition"])
    return result

if __name__=="__main__":
    kind=sys.argv[1]
    tags={"authors":R,"students":tuple(E.read("random.json")["groups"]),"test":()}[kind]
    res=run(tags)
    if kind=="test":
        print(res["controls"])
    else:
        Path("response-"+kind+".json").write_text(json.dumps(res,allow_nan=False,separators=(",",":")),encoding="ascii")
