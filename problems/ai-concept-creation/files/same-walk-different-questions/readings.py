"""Independent recomputation of selected first-round empirical questions.
Run from the archive after inspecting all w1 programs. See readings.zh.md."""
from pathlib import Path
import sys,math,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from audit_x import earlier,loaded,series,valid,TAGS
from build import stamp

def norm(a):return np.sqrt(np.sum(a*a,axis=-1))
def sn(x):return np.sign(x)
def directions(b):
    v=b[:,:6].reshape(-1,2,3)
    amp=norm(v)
    assert np.min(amp)>1.
    return amp,1000.*np.diff(v/amp[:,:,None],axis=0)

def functions():return [loaded(t+"_w1.py","measure") for t in TAGS]

def overlap(p,q):
    return float(np.minimum.outer(p,q).mean())

def volume(b):
    x=np.diff(b[:,:6],axis=0)
    s=np.linalg.svd(x-x.mean(0),compute_uv=False)
    return float(np.log((s*s/14)+1.e-4).mean()/2)

def independent(b,fun):
    a,p=directions(b)
    v=norm(p)
    def pooled(w):
        x,y=w.T
        return np.log1p(2*x*y/(x+y+1.e-12)).mean()
    c=norm(p[1:]-p[:-1])
    length=v[1:]+v[:-1]
    loss=length-norm(p[1:]+p[:-1])
    identity=(v[1:]-v[:-1])**2+loss*(2*length-loss)
    # Scale for rounding of squared quantities.
    err=np.max(abs(identity-c*c)/(1.+length*length))
    assert err<1.e-10 and loss.min()>-1.e-9
    t=np.arctan2(b[:,[0,3]],b[:,[1,4]])
    angles=(t[:,0]-t[:,1])*180./np.pi
    sustained=max(min(angles[j:j+3]) for j in range(13))
    m1=np.log1p(c*c).mean()*.5
    m3=pooled(v)
    m4=np.min(c,axis=1).mean()/2
    m5=np.log1p(10.*loss.mean(0)).mean()
    m6=sustained
    guess=[m1,volume(b),m3,m4,m5,m6]
    original=[f(b[:,:6]) for f in fun]
    assert np.allclose(original,guess,atol=1.e-10,rtol=1.e-10),(original,guess)
    z1,z2=c.T/2
    pair_a,pair_b=np.triu_indices(14,1)
    f=lambda z:.5*np.log1p((z*z).sum(2))
    all_pairs=f(p[pair_a]-p[pair_b])
    plus=f(p[pair_a]+p[pair_b])
    def delta(values):return values[pair_a+1==pair_b].mean()-values.mean()
    at=delta(all_pairs)
    odd=delta((all_pairs-plus)/2)
    mean=overlap(z1,z2)
    local=np.minimum(z1,z2)
    # Swapping the two second-satellite positions only changes these two terms.
    lost=local[1:]+local[:-1]-np.minimum(z1[1:],z2[:-1])-np.minimum(z2[1:],z1[:-1])
    fixed=v*np.sqrt(a[1:]*a[:-1])/100.
    return dict(w=[float(t) for t in guess],err=float(err),
                max_abs=float(max(abs(np.asarray(guess)-np.asarray(original)))),
                delta=float(at),odd=float(odd),level=float(-np.log(a/100).mean()),
                fixed=float(pooled(fixed)),bends=(z1,z2),expected=mean,
                relative=float(m4/mean-1) if mean>0 else None,
                swap=float(lost.mean()/(2*mean)) if mean>0 else None,
                rank=int(np.sum(angles>sustained)+1),tied=bool(len(set(angles))<15),
                S=length.sum(0),L=loss.sum(0))

def seven(R,H,angle,signs):
    turns=np.zeros(15)
    turns[1::2]=np.array(signs)*angle
    a=np.column_stack((R*np.cos(turns),np.full(15,float(H)),R*np.sin(turns)))
    return np.hstack((a,a))

def examples():
    fn=functions()
    def measure(a):
        stored=independent(a,fn)
        return stored["w"]
    d={}
    for title,(R,H,angle) in {"X1":(30,80,.02),"X5":(20,100,.01)}.items():
        a=seven(R,H,angle,[1,-1,1,-1,1,-1,1])
        b=seven(R,H,angle,[1,1,1,1,-1,-1,-1])
        def edges(x):return sorted(tuple(z) for z in np.hstack([x[1:],x[:-1]]))
        assert edges(a)==edges(b)
        assert sorted(map(tuple,a))==sorted(map(tuple,b))
        u,w=measure(a),measure(b)
        assert max(abs(np.asarray(earlier(a))-earlier(b)))<1.e-10
        assert all(abs(u[k]-w[k])<1.e-10 for k in (1,2,5))
        dist=b-a
        d[title]=dict(a=u,b=w,peak=float(abs(dist).max()),rms=float(np.mean(dist**2)**.5))
    # A single out-and-back, or two disjoint excursions. Hp and norm stay fixed.
    def pulse(v,positions):
        phase=np.zeros(15)
        phase[positions]=2.*np.arcsin(v*np.sqrt(10400.)/40000.)
        return np.column_stack((20*np.cos(phase),np.full(15,100.),20*np.sin(phase)))
    def duplicate(u):return np.hstack((u,u))
    def value(v):return np.log1p(v*v)+.5*np.log1p(4*v*v)
    larger=3.
    left,right=0.,larger
    for i in range(75):
        mid=(left+right)/2
        if 2*value(mid)<value(larger):left=mid
        else:right=mid
    single=pulse(larger,[4])
    vec=[duplicate(single),duplicate(pulse(larger/2,[4,10])),
         duplicate(pulse(right,[4,10])),np.hstack((single,pulse(larger,[10])))]
    answers=np.array([measure(v) for v in vec])
    assert np.max(np.ptp(np.array([earlier(v) for v in vec]),axis=0))<1.e-10
    assert abs(answers[0,4]-answers[1,4])<1.e-10 and abs(answers[0,0]-answers[1,0])>.01
    assert abs(answers[0,0]-answers[2,0])<1.e-10 and abs(answers[0,4]-answers[2,4])>.01
    assert max(abs(answers[0,[0,4]]-answers[3,[0,4]]))<1.e-10
    assert answers[0,3]>.01 and abs(answers[3,3])<1.e-10
    d["one_half_equalX1_shifted"]=dict(step=larger,half=larger/2,matched=right,answers=answers.tolist())
    return d

def random_ranks():
    # Number of subsets with k marked timestamps but without a run of three.
    counts={(0,0):1}
    for _ in range(15):
        nxt={}
        for (k,j),n in counts.items():
            nxt[k,0]=nxt.get((k,0),0)+n
            if j<2:nxt[k+1,j+1]=nxt.get((k+1,j+1),0)+n
        counts=nxt
    survival=[sum(counts.get((k,j),0) for j in range(3))/math.comb(15,k) for k in range(16)]
    assert math.isclose(1-survival[3],13/math.comb(15,3))
    return dict(expected=sum(survival),top3=1-survival[3],no_run=survival)

def parity(x,values,lo,hi):
    assert hi-lo==2880
    z=[]
    for i in range(lo,lo+1440,15):
        j=i+1440
        if i in values and j in values:
            a,b=x[i:i+15,:6],x[j:j+15,:6]
            u,v=np.hstack((a[:,:3],b[:,3:])),np.hstack((b[:,:3],a[:,3:]))
            diff=(volume(a)+volume(b)-volume(u)-volume(v))/2
            z.append(diff)
    return dict(n=len(z),delta=float(np.mean(z)),negative=sum(r<0 for r in z),
                relative=float(np.expm1(6*np.mean(z)))) if z else dict(n=0)

def triples(series):
    out={}
    for tag in ("normal","fixed"):
        use=[]
        for k,r in series.items():
            if k-15 in series and k+15 in series:
                def xy(a):return np.array([a["level"],a["w"][2] if tag=="normal" else a["fixed"]])
                use.append(np.concatenate([xy(r)-xy(series[k-15]),xy(series[k+15])-xy(r)]))
        n=len(use)
        out[tag]=dict(n=n)
        if n:
            a,b,c,d=np.asarray(use).T
            area=a*d-c*b
            def corr(p,q):
                return float(np.corrcoef(p,q)[0,1]) if n>1 and p.std()>0 and q.std()>0 else None
            out[tag].update(forward=corr(a,d),reverse=corr(c,b),mean=float(area.mean()),
                max_abs=float(np.max(abs(area))),positive=int((area>0).sum()),
                no_largest=float(np.mean(np.delete(area,np.argmax(abs(area))))) if n>1 else None)
    return out

def fractions(x,values,idx):
    amp,d=directions(x)
    length=norm(d)
    numer=length[1:]+length[:-1]-norm(d[1:]+d[:-1])
    denom=length[1:]+length[:-1]
    good=x[2:,6:].astype(bool)&x[1:-1,6:].astype(bool)&x[:-2,6:].astype(bool)
    errors=[]
    for i in idx:
        # A triple starting at k ends at k+2. Its last admissible index is i-6.
        mask=good[:i-7]
        if i<30 or not mask.any(0).all() or np.min(values[i]["S"])<=0:continue
        recent=[]
        for star in (0,1):
            ids=np.flatnonzero(mask[:,star])
            w=np.exp((ids-ids[-1])/12.)
            y=w@denom[ids,star]
            if y<=0:break
            recent.append(w@numer[ids,star]/y)
        past=[d["L"]/d["S"] for j,d in values.items() if j+14<=i-6 and np.min(d["S"])>0]
        if not past or len(recent)!=2:continue
        ref=np.median(past,axis=0)
        truth=values[i]["L"]/values[i]["S"]
        errors.append([abs(truth-recent),abs(truth-ref)])
    z=np.mean(errors,axis=0) if errors else None
    return dict(n=len(errors),weighted=z[0].tolist(),median=z[1].tolist()) if len(errors) else dict(n=0)

def aggregate(x,values,lo,hi):
    seq={k:r for k,r in values.items() if lo<=k<hi}
    n=len(seq)
    if not n:return {"n":0}
    rows=list(seq.values())
    def avg(name):
        v=[d[name] for d in rows if d[name] is not None]
        return float(np.mean(v)) if v else None
    a=sum(r["relative"] is not None for r in rows)
    joint=[]
    for i,r in seq.items():
        if i+60 in seq:
            q=seq[i+60]
            b,c=r["bends"]
            d,e=q["bends"]
            joint.append([r["expected"]+q["expected"],overlap(b,e)+overlap(d,c)])
    cross=np.sum(joint,axis=0)
    result=dict(n=n,
        X1=dict(delta=avg("delta"),negative=sum(t["delta"]<0 for t in rows),odd=avg("odd")),
        X3=triples(seq),
        X4=dict(relative=avg("relative"),swap=avg("swap"),available=a,
                paired_n=len(joint),hour_ratio=float(cross[0]/cross[1]-1) if joint and cross[1]>0 else None,
                corr=float(np.corrcoef([r["w"][3] for r in rows],[r["expected"] for r in rows])[0,1])
                     if n>1 and np.std([r["w"][3] for r in rows]) and np.std([r["expected"] for r in rows]) else None),
        X5=fractions(x,values,list(seq)),
        X6=dict(average_rank=avg("rank"),ties=sum(r["tied"] for r in rows),
                top3=sum(r["rank"]==3 and not r["tied"] for r in rows),
                over90=sum(r["w"][5]>90 for r in rows)))
    if hi-lo==2880:result["X2"]=parity(x,values,lo,hi)
    return result

def run(stage):
    assert stage in ("initial","D2","U2")
    if stage=="initial":
        x=np.loadtxt("train.csv",delimiter=",",skiprows=1)
        spans={"five":(0,7200),"last_two":(4320,7200)}
    elif stage=="D2":
        x=series("D2")
        spans={"day6":(7200,8640),"day7":(8640,10080),"next_two":(7200,10080),"D2":(10140,10320)}
    else:
        x=series("U2")
        spans={"U2":(10440,10620)}
    functions1=functions()
    data={i:independent(x[i:i+15,:6],functions1) for i in valid(x)}
    out=dict(stage=stage,random=random_ranks(),cases=examples(),max_error=max(r["max_abs"] for r in data.values()),
             max_identity=max(r["err"] for r in data.values()),parts={})
    for name,(lo,hi) in spans.items():
        item=aggregate(x[:hi],data,lo,hi)
        out["parts"][name]=item
        print(name,item)
    Path("readings-"+stage+".json").write_text(json.dumps(out,indent=1,allow_nan=False)+"\n",encoding="ascii")

if __name__=="__main__":run(sys.argv[1])
