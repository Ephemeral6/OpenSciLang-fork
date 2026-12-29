"""Only numerical tables go into these functions. No program, task, arm or group parameters."""
import numpy as np
STEP=1.e-4
INACTIVE=1.e-6
ACTIVE=1.e-3
WIDTH=1.e-7
RMS=1.e-4

def jacobian(call,y):
    y=np.array(y,float,copy=True).reshape(-1)
    m=np.zeros((len(y),len(y)))
    for j in range(len(y)):
        q=np.zeros_like(y)
        q[j]=STEP
        m[:,j]=(call(y+q)-call(y-q))/(2*STEP)
    assert np.isfinite(m).all()
    return m

def skeleton(a,b,gap=INACTIVE):
    _,s,v=np.linalg.svd(a,full_matrices=False)
    n=v[s<gap].T
    _,u,w=np.linalg.svd(b@n,full_matrices=False)
    D=n@w[u>ACTIVE].T
    # Orient columns for a reproducible order of the two signs.
    for q in D.T:
        if q[np.argmax(np.abs(q))]<0:q*=-1
    assert np.max(abs(D.T@D-np.eye(D.shape[1])),initial=0.)<1.e-10
    info=dict(null=int(n.shape[1]),active=int(D.shape[1]),
         tie=bool(len(u)>1 and abs(u[0]-u[1])<=1.e-10),
         smallest_visible=float(np.min(s[s>=gap])) if (s>=gap).any() else None,
         largest_ignored=float(np.max(s[s<gap])) if (s<gap).any() else None,
         active_values=u[u>ACTIVE].tolist(),
         largest_remainder=float(np.max(u[u<=ACTIVE])) if (u<=ACTIVE).any() else None)
    return D,info

def locate(a,b,y):
    D,info=skeleton(a,b)
    info["sensitivity"]={}
    for r in (1.e-7,1.e-5):
        v=skeleton(a,b,r)[1]
        info["sensitivity"][str(r)]=[v["null"],v["active"]]
    if D.shape[1]==0:return info,None
    d=D[:,0]
    p=D@(D.T@np.ravel(y))
    info.update(top=d.tolist(),projection=p.tolist(),length=float(np.linalg.norm(p)))
    return info,(d,p)

def change_set(r):
    d,p=r
    return (("small_minus",-.25*d),("small_plus",.25*d),
            ("unit_minus",-d),("unit_plus",d),("erase",-p),("reverse",-2*p))
def verify(y,selection,old,new):
    # old and new return [old input sites first, additional sites last].
    y=np.ravel(y)
    a=old(y)
    b=new(y)
    assert a.shape==b.shape and a.size>y.size
    info={}
    results={}
    for name,offset in change_set(selection):
        c=old(y+offset)
        e=new(y+offset)
        assert np.isfinite(c).all() and np.isfinite(e).all()
        drift=float(abs(c-a).max())
        rms=float(np.mean((e[y.size:]-b[y.size:])**2)**.5)
        info[name]=dict(old_max=drift,new_extra_rms=rms,passed=(drift<=WIDTH and rms>=RMS))
        if name in ("erase","reverse"):results[name]=[c,e]
    verdict=all(r["passed"] for r in info.values())
    return dict(tests=info,passes=verdict),results

def controls():
    y=np.array([2.,4.,3.,1.])
    def mapping(a):
        return lambda u:np.asarray(a,float)@u
    def extra(f):
        return lambda u:np.hstack((f(u),f(u)))
    f=mapping(np.diag([1.,1.,0.,0.]))
    g=mapping(np.diag([1.,1.,1.,0.]))
    h=mapping(np.diag([1.,0.,1.,0.]))
    a,b,c=[jacobian(z,y) for z in (f,g,h)]
    assert locate(a,b,y)[0]["active"]==1 and locate(b,a,y)[0]["active"]==0
    assert locate(a,c,y)[0]["active"]==locate(c,a,y)[0]["active"]==1
    assert locate(a,a,y)[1]==None
    assert locate(np.eye(4),b,y)[1]==None
    d=locate(a,b,y)[1]
    assert verify(y,d,extra(f),extra(g))[0]["passes"]
    # A flat derivative on a plateau does not guarantee finite invariance.
    middle=lambda u:f(u)+np.array([0.,0.,max(0.,abs(u[2]-3.)-.1),0.])
    m=jacobian(middle,y)
    bad=locate(m,b,y)[1]
    assert bad is not None and not verify(y,bad,extra(middle),extra(g))[0]["passes"]
    # Information available at training sites alone need not transfer.
    assert not verify(y,d,extra(f),lambda u:np.hstack([g(u),f(u)]))[0]["passes"]
    return dict(one_gain=True,no_gain=True,full_rank=True,gain_and_loss_equal_rank=True,
                plateau_rejected=True,training_only_rejected=True)
if __name__=="__main__":print(controls())
