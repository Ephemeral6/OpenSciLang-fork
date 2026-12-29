"""Was the operation present in the L24 candidate, separately from its final selection?
Post hoc example, selected for an explicit quadratic in an unprompted draft.
Only the speaker's inspected candidate and training/development data are needed for 'early'.
For 'rounds' also read the inspected frozen L24 programs. No held-out response is used.
"""
import hashlib,json,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
from response import T
SOURCE="candidate-initial.txt"
SHA="a1cffae52ed878f2d4999ff566a3a05958a19074df01e0946bff6a5e6c9b97d4"
def candidate():
    raw=Path(SOURCE).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==SHA
    m={}
    exec(compile(raw,SOURCE,"exec",dont_inherit=True),m)
    return m
def term(x):
    return np.sqrt(.6)*np.log(x[:,0]/.9)**2
def direct(m,x,y,q):
    fn=m["build"]
    old=m["_kernel"]
    def alter(a,b,z):
        k=old(a,b,z)
        if z:k-=np.outer(term(a),term(b))
        return k
    z=fn(x.copy(),y.copy())
    whole=E.responses(z[0],q)
    other=E.responses(z[1],q)
    try:
        m["_kernel"]=alter
        smaller=E.responses(fn(x.copy(),y.copy())[0],q)
    finally:
        m["_kernel"]=old
    return np.stack([whole,smaller,other])
def kernel(x,z):
    a,b,c,d=x.T
    e,f,g,h=z.T
    t=np.log(a/.9)
    u=np.log(e/.9)
    l=np.log(b)+.23*t
    r=np.log(f)+.23*u
    v,w=np.log(c),np.log(g)
    def dist(p,q):return (p[:,None]-q[None,:])**2
    dd=dist(d,h)
    dv=dist(v,w)
    R=dist(l,r)/1.25**2+(dd+dv)/.85**2
    y=np.tanh(l+.25)
    j=np.tanh(r+.25)
    G=dist(y,j)+.3*dv+dd
    level=4.+np.outer(l,r)+.5*np.outer(v,w)+np.exp(-R/2)+.035*np.exp(-3*R)
    change=1.+np.outer(y,j)+.8*np.exp(-1.5*G)
    return level+np.outer(t,u)*change
def weights(x,q):
    # Independent construction with a single column update.
    a=kernel(x,x)+.015*np.eye(len(x))
    b=kernel(q,x)
    r=np.linalg.cholesky(a)
    def solve(y):return np.linalg.solve(r.T,np.linalg.solve(r,y))
    no=solve(b.T).T
    u=term(x)
    t=solve(u)
    v=term(q)-no@u
    jump=np.outer(v,t)/(1.+u@t)
    return np.stack([no+jump,no])
def tests(d):
    x=d[:,:4]
    b=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
    ix,q=[],[]
    for j in np.unique(x[:,2:],axis=0):
        a=np.flatnonzero((x[:,2:]==j).all(1))
        z=b[(b[:,2:]==j).all(1)]
        if len(a)==3 and len(z)==1:
            ix.append(a[np.argsort(x[a,0])])
            q.append(z[0])
    ix,q=np.array(ix),np.array(q)
    u=np.log(x[ix,0])
    l=(u[:,2]-u[:,1])/(u[:,2]-u[:,0])
    c=np.column_stack([l,-np.ones(len(l)),1-l])
    assert abs((c*u).sum(1)).max()<1.e-12
    mat=np.zeros((len(ix),len(x)))
    for j in range(len(ix)):
        mat[j,ix]=c
        mat[j,ix[j]]=0
    return q,mat
def perturb(d,evaluate):
    x,y=d[:,:4],d[:,4:]
    q,mat=tests(d)
    raw=[]
    for j,delta in enumerate(mat):
        for r in (.12,.30):
            f,g=[evaluate(x,y+h*delta[:,None]*T,q[j:j+1])[:,0] for h in (r,-r)]
            raw.append(((f-g)@T)/(16*r))
    ans=np.array(raw)
    return dict(groups=len(q),mean=ans.mean(0).tolist(),values=ans.tolist())
def table(x,y,q,a,predict):
    values=predict(x,y,q)
    err=values-a
    return dict(n=len(q),rmse=np.sqrt((err**2).mean((1,2))).tolist(),
                shape_rmse=np.sqrt(((err-err.mean(2,keepdims=True))**2).mean((1,2))).tolist())
def within(fn):
    d=E.training(1)
    x,y=d[:,:4],d[:,4:]
    out={}
    for k,col in [("high",max(x[:,0])),("low",min(x[:,0])),("middle",np.unique(x[:,0])[1])]:
        a=x[:,0]==col
        out[k]=table(x[~a],y[~a],x[a],y[a],fn)
    labels=np.unique(x[:,2:],axis=0)
    rows=[]
    for key in labels:
        ok=(x[:,2:]==key).all(1)
        rows.append(fn(x[~ok],y[~ok],x[ok])-y[ok])
    error=np.concatenate(rows,axis=1)
    out["pair"]=table(x,y,x,np.zeros_like(y),lambda x,y,q:error)
    for tag in ("v1","v2"):
        a=E.panel(tag)
        out[tag]=table(x,y,a[:,:4],a[:,4:],fn)
    return out
def audit():
    m=candidate()
    def fn(x,y,q):
        v=direct(m,x,y,q)
        assert np.max(abs(weights(x,q)@y-v[:2]))<2.e-10
        return v
    out={"sha":SHA,"development":within(fn)}
    for s in (1,3):
        d=E.training(s)
        diag=perturb(d,fn)
        q,mat=tests(d)
        w=weights(d[:,:4],q)
        calc=np.einsum("kij,ij->ik",w,mat)
        test=np.array(diag["values"])[:,:2]
        err=float(abs(test-np.repeat(calc,2,axis=0)).max())
        assert err<2.e-10
        diag["max_error"]=err
        diag["averages_independent"]=calc.mean(0).tolist()
        diag["removal"]=float((calc[:,0]-calc[:,1]).mean())
        out[str(len(d))]=diag
    return out
def official():
    v={}
    for s in [1,2,3]:
        name="L24_model"+str(s)+".py"
        build=E.get_code(name)["build"]
        def f(x,y,q):return np.stack([E.responses(z,q) for z in build(x.copy(),y.copy())])
        v[name]=dict(sha=E.digest(Path(name).read_bytes()),development=within(f),
                     fit43=perturb(E.training(1),f),fit55=perturb(E.training(3),f))
    return v
if __name__=="__main__":
    g=sys.argv[1]
    val={"early":audit,"rounds":official}[g]()
    b=(json.dumps(val,allow_nan=False,indent=1)+"\n").encode("ascii")
    file=Path("candidate-"+g+".json")
    if not file.exists():
        with file.open("xb") as h:h.write(b)
    assert file.read_bytes()==b
    if g=="early":
        for n in ("43","55"):print(n,val[n]["groups"],val[n]["mean"],val[n]["max_error"])
        print(val["development"])
    else:
        for name,v in val.items():print(name,v["fit43"]["mean"],v["fit55"]["mean"])
