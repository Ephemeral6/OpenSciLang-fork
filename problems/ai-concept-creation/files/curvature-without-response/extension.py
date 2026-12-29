"""Separate an implemented extension, current responsiveness and explicit advice.
Read all six source listings first. 'forecast' uses only B inputs.
Use 'score' only after the later trials have all been sealed.
"""
from pathlib import Path
import json,sys,datetime as dt
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from before_submission import perturb,tests,within
import experiment as E
from response import T
NAMES=["L2"+str(i) for i in range(1,7)]
KEYS=("L21","L26")
def write(name,data):
    b=(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=1)+"\n").encode("utf8")
    p=Path(name)
    if not p.exists():
        with p.open("xb") as g:g.write(b)
    assert p.read_bytes()==b
def methods(tag,variant):
    src=tag+"_model1.py"
    m=E.get_code(src)
    assert variant in ("observed","unbounded","cut")
    if variant=="unbounded":
        if tag=="L21":
            m["_square"]=lambda v:v*v
        elif tag=="L26":
            underlying=m["_features"]
            def plain(x):
                vals=underlying(x)
                return (*vals[:-1],vals[0]**2)
            m["_features"]=plain
        else:raise ValueError(tag)
    if variant=="cut":
        if tag=="L21":
            underlying=m["_response"]
            def zero(g,t):
                s,a=underlying(g,t)
                return s,np.zeros_like(a)
            m["_response"]=zero
        elif tag=="L26":
            underlying=m["_cov"]
            def delete(l,r,transport):
                return underlying(l,r,transport,bend=0.)
            m["_cov"]=delete
        else:raise ValueError(tag)
    return m
def function(m):
    def run(x,y,z):
        p=m["build"](x.copy(),y.copy())
        return np.stack([E.responses(v,z) for v in p])
    return run
def direct_curve(m):
    # All 21 groups, hold other input columns fixed. None of these are B outcomes.
    data=E.training(1)
    x,y=data[:,:4],data[:,4:]
    inds=np.unique(x[:,2:],axis=0,return_index=True)[1]
    base=x[inds].copy()
    assert len(inds)==21
    level=np.arange(8.)-3.5
    linear=level/(np.linalg.norm(level)*np.sqrt(8))
    assert np.max(abs(linear-m["_basis"]()[:,1]))<1.e-12
    results=[]
    for g in m["build"](x.copy(),y.copy()):
        def v(t):
            z=base.copy()
            z[:,0]=.905*np.exp(t)
            return E.responses(g,z)@linear
        inside=(v(.2)+v(-.2)-2*v(0.))/.04
        outside=(v(.6)+v(.4)-2*v(.5))/.01
        results.append(dict(inside=inside.tolist(),max_abs_out=float(abs(outside).max()),
            mean=float(inside.mean()),active=int(np.sum(abs(inside)>1.e-8))))
    return results

def manual_accel():
    # Reconstruct the tilt formula from group sums and fixed coefficients.
    d=E.training(1)
    keys=np.unique(d[:,2:4],axis=0)
    basis=(np.arange(8.)-3.5)/np.sqrt(42.*8.)
    values=[]
    for key in keys:
        rows=d[(d[:,2:4]==key).all(1)]
        v=np.log(rows[:,0]/.905)
        ell=(np.log(rows[:,1])+v*(.23+.10*np.tanh(1.7*np.log(rows[:,2])))).mean()
        r=np.mean(rows[:,4:]@basis)
        gate=.5-.5*np.tanh((ell-.82)*2.5)
        slope=.8*gate*np.exp(-.5*((r+.32)/.34)**2)
        accel=.8*gate*np.clip((.4-r)*1.4,0.,1.)
        corrected=r-v.mean()*slope-.5*np.mean(v*v)*accel
        target=.8*gate*np.clip((.4-corrected)*1.4,0.,1.)
        values.append(float(target))
    return values
def check_invariance():
    d=E.training(1)
    q,mat=tests(d)
    # Change the frequency shape and the coefficients in each group.
    x,y=d[:,:4],d[:,4:]
    b=E.panel("v1")[:,:4]
    z=np.vstack((x,b,q))
    rows=[]
    for variant in ("observed","unbounded","cut"):
        m=methods("L21",variant)
        fn=function(m)
        base=fn(x,y,z)
        worst=0.
        nonzero=0.
        for i,a in enumerate(mat):
            p=np.arange(1,9,dtype=float)
            form=np.sin(p*(i+1))
            # a has zero sum and zero log-speed moment inside every group.
            change=a[:,None]*form
            v=fn(x,y+change,z)
            worst=max(worst,float(np.max(abs(base-v))))
            # Positive control. Add a nonzero common offset.
            nonzero=max(nonzero,float(np.max(abs(fn(x,y+change+1.,z)-v))))
        assert worst<1.e-10 and nonzero>.9
        rows.append(dict(variant=variant,invariant_max=worst,control_max=nonzero))
    return rows
def check_role(tag):
    d=E.training(1)
    x,y=d[:,:4],d[:,4:]
    out={}
    for variant in ("observed","unbounded","cut"):
        m=methods(tag,variant)
        fn=function(m)
        val=perturb(d,fn)
        val["feedback"]=within(fn)
        if tag=="L21":val["direct"]=direct_curve(m)
        out[variant]=val
    return out
def boundaries(tag):
    data=E.training(1)
    x,y=data[:,:4],data[:,4:]
    allx=E.training(3)[:,:4]
    b=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
    assert b.shape==(24,4)
    q=np.vstack([allx,b])
    base=methods(tag,"observed")
    val=np.stack([function(m)(x,y,q) for m in (base,methods(tag,"unbounded"),methods(tag,"cut"))])
    assert np.array_equal(val[0,:,:55],val[1,:,:55])
    delta=val[0,:,55:]-val[1,:,55:]
    offset=.905 if tag=="L21" else .9
    threshold=.35 if tag=="L21" else .30
    u=np.log(q[:,0]/offset)
    assert max(abs(u[:55]))<threshold and min(u[55:])>threshold
    scale=(u[-1]-threshold)**2
    f=np.log(np.array([.571428571,.714285714,.892857143,1.142857143,1.428571429,1.785714286,2.25,2.857142857]))
    expected=[]
    if tag=="L26":
        # Only the test-to-training covariance changes. The same offset applies
        # to every queried row at a common speed, including new groups.
        right=base["_features"](x.copy())
        t=f-f.mean()
        operator=.2*np.ones((8,8))+.55*np.outer(t,t)
        factor=-scale*np.kron(right[-1].reshape(1,-1),operator)
        for transport in (.8,0.):
            a=base["_cov"](right,right,transport)+base["_noise"](len(x))
            r=np.linalg.cholesky(a)
            w=np.linalg.solve(r.T,np.linalg.solve(r,y.ravel()))
            expected.append(np.tile(factor@w,(len(b),1)))
        expected=np.array(expected)
        assert abs((expected[:,1:]-expected[:,:1])).max()==0.
        span=np.column_stack([np.ones(8),t])
    else:
        # A known group's x2 does not change its prediction. For an unseen
        # group, hold the transformed ell rather than raw x2 fixed, recovering
        # the interior curvature vector without using held-out labels.
        def change(v):
            z=b.copy()
            coeff=.23+.10*np.tanh(1.7*np.log(b[:,2]))
            z[:,1]=b[:,1]*np.exp((np.log(b[:,0]/.905)-v)*coeff)
            z[:,0]=.905*np.exp(v)
            return function(base)(x,y,z)
        dd=(change(-.2)+change(.2)-2*change(0.))/.04
        expected=-.5*scale*dd
        span=base["_basis"]()[:,[1,3]]
    err=float(np.max(abs(delta-expected)))
    assert err<1.e-9,err
    projector=span@np.linalg.pinv(span)
    residual=float(abs(delta@projector-delta).max())
    assert residual<1.e-9
    detail=[]
    for a in delta:
        detail.append(dict(changed=int((np.max(abs(a),axis=1)>1.e-10).sum()),
                           rmse=float(np.sqrt((a*a).mean())),max_abs=float(abs(a).max()),
                           row_means_max=float(abs(a.mean(axis=1)).max()),
                           deviation_max=float(abs(a-a[0]).max())))
    return dict(t_train=np.unique(u[:55]).tolist(),t_B=np.unique(u[55:]).tolist(),
       cap=threshold,earlier_max=float(abs(val[0,:,:55]-val[1,:,:55]).max()),
       B_delta=detail,reconstruction_max=err,subspace_max=residual,forecasts=val[:,:,55:].tolist())
def history():
    data=E.read("host-L21-r1.json")
    assert sorted(data)==NAMES
    def stamp(s):return dt.datetime.strptime(s,"%Y-%m-%d %H:%M:%S UTC")
    info={}
    for t in NAMES:
        e=data[t][0]
        assert len(data[t])==1 and e["phase"]==1 and not e["error"]
        limit=dt.datetime.strptime(e["question"].split("务必在北京时间 ")[1][:19],"%Y-%m-%d %H:%M:%S")-dt.timedelta(hours=8)
        start=stamp(e["start"]);stop=stamp(e["stop"])
        info[t]=dict(seconds=(stop-start).seconds,allowed=(limit-start).seconds,late=(stop-limit).total_seconds())
    return info
def main():
    data=E.training(1)
    alltags={}
    for k in NAMES:
        fn=function(methods(k,"observed"))
        alltags[k]=perturb(data,fn)
        print(k,alltags[k]["mean"],flush=True)
    val=dict(times=history(),all=alltags,diagnostics={},boundaries={},invariance=check_invariance())
    for k in KEYS:
        d=check_role(k)
        assert d["observed"]["mean"]==alltags[k]["mean"]
        val["diagnostics"][k]=d
        val["boundaries"][k]=boundaries(k)
        print(k,"cut",d["cut"]["mean"],flush=True)
        print(k,"boundaries",val["boundaries"][k]["B_delta"],flush=True)
    a=val["diagnostics"]["L21"]
    err=float(abs(np.array(manual_accel())-a["observed"]["direct"][0]["inside"]).max())
    assert err<1.e-10
    val["manual_acceleration_max"]=err
    assert max(abs(np.array(a["cut"]["direct"][0]["inside"])))<1.e-10
    for m in ("observed","cut","unbounded"):print(m,a[m]["direct"][0])
    v=function(methods("L24","observed"))
    val["L24_folds"]=within(v)
    print("clock",val["times"])
    write("extension.json",val)
if __name__=="__main__":
    if sys.argv[1:]==["forecast"]:main()
    else:raise ValueError("forecast")
