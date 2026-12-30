"""Post-scan audit for L32, restricted to changing only the level of each curve.
No A/B/C sound levels. This diagnostic does not change the detector thresholds."""
import sys,math,json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
from probe import save,queries,interfaces
def groups(x):
    for pair in np.unique(x[:,2:],axis=0):
        ids=np.flatnonzero(np.all(x[:,2:]==pair,axis=1))
        if len(ids)==3:yield ids[x[ids,0].argsort()]
def single(x,ids,z):
    # No participant-specific code calls in this formula.
    v=np.log(x[ids,0]/.9)
    c=np.array([v[2]-v[1],v[0]-v[2],v[1]-v[0]])
    c/=np.linalg.norm(c)
    assert max(abs(c.sum()),abs(v@c))<1.e-13
    s=1-.9/x[ids,0]
    u=s-s.mean()
    ell=np.mean(np.log(x[ids,1])+.23*v)
    alpha=.6/(1.+math.exp(4*(1.2-ell)))
    factor=alpha*(u@c)/(u@u)
    sel=np.all(z[:,2:]==x[ids[0],2:],axis=1)
    # All query log-speeds in the data lie within the unmodified window.
    test=np.log(z[:,0]/.9)
    train=np.log(x[:,0]/.9)
    assert np.min(test)>=train.min()-.55 and np.max(test)<=train.max()+.55
    out=np.zeros(len(z))
    out[sel]=factor*(1.-.9/z[sel,0]-s.mean())
    d=np.zeros(len(x))
    d[ids]=c
    return np.repeat(d,8)/math.sqrt(8),np.repeat(out,8)/math.sqrt(8),float(alpha),float(np.linalg.norm(u)*abs(factor))
def run():
    data=E.training(1)
    x=data[:,:4];y=data[:,4:].ravel()
    q=queries()
    pre=interfaces("L32",1)(q)
    post=interfaces("L32",2)(q)
    old,new=pre(y),post(y)
    gain=E.read("probe-L32.json")["gain"]
    result=[]
    basis=[];predictions=[]
    for ids in groups(x):
        u,b,a,s=single(x,ids,q)
        d0=[];d1=[];responses=[]
        for step in (-1.,-.25,.25,1.):
            d0.append(float(abs(pre(y+step*u)-old).max()))
            c=post(y+step*u)-new
            d1.append(float(abs(c-step*b).max()))
            responses.append(float(np.sqrt(np.mean(c[344:]**2))))
        assert max(d0+d1)<1.e-8
        result.append(dict(ids=ids.tolist(),weight=a,singular=s,old_max=max(d0),
                    reconstruction_max=max(d1),extra_rms=responses,
                    dev_max=float(np.max(abs(b[344:55*8]))),
                    B_rms=float(np.sqrt(np.mean(b[55*8:]**2))),
                    coefficient=float(y@u),unit_test=min(responses)>=.0001,above=bool(s>.001)))
        basis.append(u)
        predictions.append(b)
    # Seven directions have disjoint support; three-setting curvature vanishes
    # in the earlier version but each new nonzero response is independent.
    B=np.stack(basis,axis=1)
    P=np.stack(predictions,axis=1)
    assert B.shape==(344,7)
    assert abs(B.T@B-np.eye(7)).max()<1.e-12
    sv=np.linalg.svd(P[:344],compute_uv=False)
    assert np.allclose(np.sort([r["singular"] for r in result])[::-1],sv,atol=1.e-12)
    assert 0<sv[-1] and sum(sv>.001)==2
    assert max(abs(sv[:2]-gain["active_values"]))<1.e-8
    assert abs(sv[2]-gain["largest_remainder"])<1.e-8
    sel=np.array([r["above"] for r in result])
    gaps=[]
    for w in [sel,~sel,np.ones(7,bool)]:
        shift=B[:,w]@(B[:,w].T@y)
        actual=post(y-shift)-new
        formula=-P[:,w]@(B[:,w].T@y)
        gaps.append(dict(n=int(w.sum()),max_error=float(abs(formula-actual).max()),
                    old_max=float(abs(pre(y-shift)-old).max()),
                    projection_gap=float(abs(shift-np.array(gain["projection"])).max()),
                    dev_max=float(abs(actual[344:55*8]).max()),
                    B_rms=float(np.sqrt(np.mean(actual[55*8:]**2)))))
    assert max(d["max_error"] for d in gaps)<1.e-8
    out=dict(rows=result,sv=sv.tolist(),projection=gaps,
             sensitivity={str(t):int(sum(sv>t)) for t in (.01,.001,.0001,.00001,.000001,.0000001,.00000001)})
    print(out["sv"],out["sensitivity"],gaps)
    print([(r["ids"],r["unit_test"]) for r in result])
    save("audit-L32.json",out)
if __name__=="__main__":run()
