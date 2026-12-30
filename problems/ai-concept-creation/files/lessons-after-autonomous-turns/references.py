"""Reference scores and fixed phase hypothesis for the Y trials."""
from pathlib import Path
import numpy as np
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parent))
from trials import MONTHS,learn,archive,flat,point,compact,write,grade

def harmonics(t):
    r=np.asarray(t)*np.pi/720.
    return np.stack((np.ones_like(r),np.cos(r),np.sin(r),np.cos(2*r),np.sin(2*r)),axis=-1)

def choose_endpoints(b,m):
    d=b[:,-1]-b[:,0]
    rms=np.sqrt(np.mean(d*d,axis=0))
    assert (rms>0).all()
    a=((d/rms)[:,:,None]*harmonics(m)[:,None,:]).reshape(len(b),-1)
    coef=np.linalg.solve(a.T@a/len(b)+.05*np.eye(30),a.mean(0)).reshape(6,5)
    return coef/rms[:,None]

def peaks():
    x,m=learn(1)
    # Chronological first three days. Match the first 275 valid blocks.
    ids=np.flatnonzero(m==960)
    assert len(ids)>=4 and ids[3]==275
    q=ids[3]
    h=harmonics((m[:q]+7)%1440)[:,:3]
    y=x[:q,:,1::3].mean(1)
    c=np.linalg.lstsq(h,y,rcond=None)[0]
    return np.arctan2(c[2],c[1])*720/np.pi%1440

def vector_turn(x):
    v=x.reshape(-1,15,2,3)
    u=v/np.linalg.norm(v,axis=-1,keepdims=True)
    d=np.diff(u,axis=1)*1000.
    a=d[:,:-1];b=d[:,1:]
    z=(np.cross(a,b)*u[:,1:-1]).sum((1,3))
    energy=(a*a+b*b).sum((1,3))
    v=2*z/(energy+.26)
    return v[:,0]-v[:,1]

def application(m,p):
    on=((m[:,None]+7-p)%1440>=1080)
    return on[:,0].astype(int)-on[:,1].astype(int)

def references(s):
    x,m=learn(s)
    k=peaks()
    h=harmonics(np.arange(1440))
    beta=[choose_endpoints(z,m) for z in (x,flat(x))]
    def end(b,t,f):
        return float((b[-1]-b[0])@beta[int(f)]@h[t])
    def phase(b,t,f):
        w=application(np.array([t]),k)[0]
        return -float(w)*float(vector_turn(b)[0])
    def old(b,t,f):
        return 0.
    return dict(end=end,phase=phase,old=old)

def control():
    b,m=learn(1)
    assert [point(g) for g in (2e-10,1.e-10,0,-1.e-10,-2e-10)]==list("WTTTL")
    z=b[:20].copy()
    z[:,:,0]=np.arange(15)
    z[:,:,1]=np.sin(np.arange(15)*2.)
    fs=dict(rise=lambda b,t,f:b[-1,0]-b[0,0],fall=lambda b,t,f:b[0,0]-b[-1,0],
            level=lambda b,t,f:b[0,0]+b[-1,0],wave=lambda b,t,f:b[1,1]-b[-2,1])
    r=grade(fs,z,m[:20])
    assert [r["R"][k]["accuracy"] for k in ("rise","fall","level")]==[1.,0.,.5]
    assert [r["F"][k]["accuracy"] for k in ("rise","fall","level")]==[.5,.5,.5]
    assert r["F"]["wave"]["accuracy"] in (0.,1.)
    assert np.allclose(peaks(),[989.69,1237.39],atol=.01)
    groups={}
    for ym in MONTHS:
        y,v,i=archive(ym)
        d=application(v,peaks())
        for a in [y,flat(y)]:
            assert np.allclose(vector_turn(a),-vector_turn(a[:,::-1]),atol=1.e-12,rtol=0.)
        days=[int(np.sum((i-480)//1440==t)) for t in range(8)]
        groups[ym]=dict(n=len(y),active=int(np.sum(d!=0)),days=days,usable=sum(t>=60 for t in days)>=6)
    return dict(positive_and_negative=r,groups=groups,utc_peak=peaks().tolist())
def main():
    checks=control()
    print(checks["groups"])
    saved={ym:archive(ym) for ym in MONTHS}
    data=dict(controls=checks,scores={})
    for s in (1,2,3):
        v=references(s)
        out={ym:grade(v,x,m,True) for ym,(x,m,i) in saved.items()}
        data["scores"][str(s)]=out
        for ym,row in out.items():
            print(s,ym,[tuple(round(r[k]["accuracy"],6) for k in v) for r in row.values()],flush=True)
    write("controls.json",data)

if __name__=="__main__":main()
