"""Independent archive algebra and ridge calculations for readout.py.
Uses the same reviewed numerical functions and minute grid. No future answers in regressors."""
from pathlib import Path
import sys,json,csv
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from trial import load, build, predict

LEVELS={"train":(4320,8640,None),"D2":(10140,10320,"bridge"),"U2":(10440,10620,"final")}
membership=np.array([0,1,2,3,3,2,3,2,0,1,4,5])
D=np.eye(6)[membership]
center=D/np.sum(D,axis=0)
projection=center@D.T
contrast=np.zeros((12,6))
for k,(u,v) in enumerate(((0,8),(1,9),(2,5),(2,7),(3,4),(3,6))):
    js=np.flatnonzero((membership==membership[u])&(np.arange(12)<v))
    contrast[js,k]=1
    contrast[v,k]=-len(js)
    contrast[:,k]/=np.linalg.norm(contrast[:,k])
assert np.allclose(projection+contrast@contrast.T,np.eye(12))
assert np.allclose(contrast.T@D,0.)

def js(f):return json.loads(Path(f).read_bytes())
def samples(x,lo,hi):return [i for i in range(lo,hi,15) if x[i:i+15,6:].all()]
def minute_grid(section):
    lo,hi,suffix=LEVELS[section]
    x=build(suffix)[:hi]
    return x,samples(x,lo,hi)

def stored(section):
    a=np.loadtxt("original-"+section+".csv",delimiter=",",skiprows=1,ndmin=2)
    if a.shape[0]==0:return {}
    return {int(v[0]):v[1:].reshape(3,12) for v in a}

def check_old(section,x,idx,bank):
    assert set(bank)==set(idx)|{i-1440 for i in idx}
    if not idx:return dict(n=0)
    m=[load("Z"+str(j)+"_"+a,"measure") for j in range(1,7) for a in ("q","r")]
    old=js("old-"+section+".json")
    assert len(idx)==old["n"]
    def true(i):
        return np.array([f(x[i:i+15,:6]) for f in m])
    ref=np.stack([true(i) for i in samples(x,0,7200)]).std(axis=0)
    y=np.stack([true(i) for i in idx])/ref
    assert np.max(abs(y@projection-y))<1.e-11
    delta=0.
    out={}
    p=np.stack([bank[i] for i in idx])/ref
    for v in range(3):
        a=p[:,v,:]
        merged=a@projection
        abs1=np.mean(abs(a-y),axis=1)
        abs2=np.mean(abs(merged-y),axis=1)
        assert (abs2<=abs1+1e-11).all()
        given=old["panels"][str(v+1)]
        checks=(abs1.mean(),abs2.mean(),np.mean((a-y)**2),np.mean((merged-y)**2),np.mean((a-merged)**2))
        for k,t in zip(("absolute","merged","square","merged_square","dispersion"),checks):
            assert abs(t-given[k])<1e-11
        assert sum(abs1-abs2>1e-11)==given["improve"]
    # Recompute the original numerical programs for scored periods in reverse order.
    if section!="train":
        for v in range(3,0,-1):
            f=[load(f"Z{j}_m{v}","predict") for j in range(1,7)]
            for i in sorted(bank,reverse=True):
                checked=[predict(f[j//2],x[:i-5],m[j],j%2)[0] for j in range(11,-1,-1)]
                delta=max(delta,float(max(abs(np.asarray(checked)[::-1]-bank[i][v-1]))))
        assert delta<1.e-8
    return dict(max_original_difference=delta if section!="train" else None,n=len(idx),
                rerun_outputs=36*len(bank) if section!="train" else 0)

def generate(h,func):
    # Rebuild the same columns in a different order.
    def old(d):return func(h[len(h)-d-15:len(h)-d,:6])
    b=h[-15:]
    recent=old(0)
    prev=sum(old(j) for j in (60,45,30,15))/4
    theta=(len(h)+5)*np.pi/720
    yesterday=old(1420)
    return np.r_[recent, yesterday,prev,b[:,:6].std(0),b[-1,:6]-b[0,:6],
                 b.mean(0),b[-1,:6],np.cos(theta),np.sin(theta)]

def matrix(bank,idx,version,common):
    def old(minute):
        row=bank[minute][version].copy()
        row[7]/=800*np.pi
        return row
    now=np.array([old(i) for i in idx])
    prior=np.array([old(i-1440) for i in idx])
    means=np.column_stack((now@center,common))
    return dict(raw=common,M=means,H=np.column_stack((now@contrast,means)),
                L=np.column_stack((prior@contrast,means)))

def dual(A,y,B):
    mu=A.mean(0)
    z=A-mu
    scale=np.sqrt(np.mean(z*z,axis=0))
    scale[scale<=1.e-12]=1.
    X=z/scale
    alpha=np.linalg.solve(X@X.T+len(y)*np.eye(len(y))/10,y-y.mean())
    return y.mean()+((B-mu)/scale@X.T)@alpha

def check_new(section,z,J,Z):
    x,I=minute_grid("train")
    X=stored("train")
    res=js("read-"+section+".json")
    with open("read-"+section+".csv",encoding="ascii") as f:
        tab={(r["tag"],r["version"],int(r["minute"])):r for r in csv.DictReader(f)}
    assert len(tab)==36*len(J)
    checks=0
    err=0.
    absolute=0.
    for t,report in res["tasks"].items():
        m=load(t,"measure")
        common1=np.stack([generate(x[:i-5],m) for i in I])
        common2=np.stack([generate(z[:i-5],m) for i in J])
        y=np.array([m(x[i:i+15,:6]) for i in I])
        true=np.array([m(z[i:i+15,:6]) for i in J])
        scale=np.std([m(x[i:i+15,:6]) for i in samples(x,0,7200)])
        assert abs(scale-report["scale"])<1.e-9*max(1.,scale)
        for v in range(3):
            A=matrix(X,I,v,common1)
            B=matrix(Z,J,v,common2)
            for k in ("last","raw","M","H","L"):
                out=common2[:,0] if k=="last" else dual(A[k],y,B[k])
                saved=np.array([float(tab[t,str(v+1),j][k]) for j in J])
                absolute=max(absolute,float(np.max(abs(out-saved))))
                err=max(err,float(np.max(abs(out-saved))/scale))
                expected=report[str(v+1)]["loss"][k]
                assert abs(np.mean(abs(true-out))/scale-expected)<1.e-7
                checks+=len(J)
    assert err<1.e-7
    return dict(decoder_outputs=checks,max_difference=absolute,max_scaled_difference=err)

def main(section):
    x,idx=minute_grid(section)
    bank=stored(section)
    out=check_old(section,x,idx,bank)
    if section!="train" and idx:out.update(check_new(section,x,idx,bank))
    print(out)
    Path("audit-"+section+".json").write_text(json.dumps(out,allow_nan=False,indent=1)+"\n",encoding="ascii")

if __name__=="__main__":main(sys.argv[1])
