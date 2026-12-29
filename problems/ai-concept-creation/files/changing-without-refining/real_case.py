"""Certify the information retained by a frozen real-arithmetic map in case R.
The tested program uses floating point. No assertion here bounds all possible
roundoff in its intermediate calls. See the accompanying derivation.
Use Python with assertions enabled, NumPy and one BLAS thread. Read both
L46 sources before calling this script. Recomputed coefficient digests can
vary across implementations. All inequalities are checked anew using integers.
"""
from fractions import Fraction as Q
from pathlib import Path
import hashlib, json, sys
import numpy as np

root=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
d=2**96
n=43
p=8*n

def integer(f):
    a,b=float(f).as_integer_ratio()
    assert d%b==0
    return a*(d//b)
def dy(z):
    return np.array([[integer(v) for v in row] for row in z],dtype=object)
def eye(size):
    return np.eye(size,dtype=object)
def rep(z):
    return np.repeat(z,8,axis=0)
def sum8(z):
    return z.reshape(n,8,-1).sum(axis=1)
def center8(z):
    return 8*z-rep(sum8(z))
def f2(z):
    return sum(k*k for k in z.flat)
def less(s,a,k,b):
    # s/a**k < b**k. s is a sum of squares or fourth-power bound.
    b=Q(str(b))
    assert type(s) is int and type(a) is int and s*b.denominator**k < (a*b.numerator)**k,(s/a**k,b)
    return float(s/a**k)**(1/k)
def fro(z,div,b):
    return less(f2(z),div,2,b)
def rho(z,div,b):
    return less(f2(abs(z).sum(axis=1)),div*10**7,2,b)
def inverse_bound(C,guess,limit):
    G=dy(np.linalg.inv(guess))
    a=fro(G,d,limit-1)
    res=fro(G@C-d*d*eye(len(C)),d*d,"0.0001")
    assert 10000*(limit-1)<9999*limit
    return [a,res]
def sha(*arrays):
    h=hashlib.sha256()
    for z in arrays:h.update(z.astype("<f8").tobytes(order="C"))
    return h.hexdigest()

def exp_bounds(a,b):
    # 0 <= a / b <= 20. Terms through 100 and an upper bound on the tail.
    assert 0<=a<=20*b
    lo=hi=left=right=d
    for k in range(1,102):
        lo=(lo*a)//(b*k)
        hi=(hi*a+b*k-1)//(b*k)
        if k<=100:
            left+=lo
            right+=hi
    return left,right+2*hi

def gradient(y):
    result=[]
    for row in dy(y):
        bounds=[exp_bounds(23*(v-min(row)),20*d) for v in row]
        low=sum(a for a,b in bounds)
        high=sum(b for a,b in bounds)
        g=[(a*d)//high for a,b in bounds]
        g[-1]+=d-sum(g)
        assert min(g)>0 and sum(g)==d
        for w,(a,b) in zip(g,bounds):
            assert (w*10**10-d)*high<=a*d*10**10
            assert (w*10**10+d)*low>=b*d*10**10
        result.append(g)
    W=np.zeros((n,p),dtype=object)
    for i,r in enumerate(result):W[i,8*i:8*i+8]=r
    return W

def verify(c,b,k,h,pc,W):
    # Generate real-valued guesses. Validity of the claims below only
    # depends on integer checks, including this approximate left inverse.
    C,B,K,H,PC=[np.asarray(z,dtype=float)/float(d) for z in (c,b,k,h,pc)]
    w=np.asarray(W,dtype=float)/float(d)
    E=np.kron(np.eye(n),np.ones((8,1)))
    s=np.linalg.solve(H.T,K.T).T
    ab=PC/160.+.85*E@s@(w@B)
    u=np.linalg.solve(ab.T,B.T).T
    v=(.85*u@E)@s
    U=dy(u)
    V=dy(v)
    ue=sum8(U.T).T
    # R = B - V W B - U (I - 17 E D/20) C
    r=160*(d*d*b - V@(W@b)) - d*(U@pc)
    # R2 = V H - 17 U E K/20
    r2=20*(V@h)-17*(ue@k)
    rr=fro(r,160*d**3,"0.00000019")
    ss=fro(r2,20*d**2,"0.0000001")
    assert Q("0.00000019")*5000+Q("0.0000001")*300<Q(".001")
    assert Q(".639")+Q("0.0000001")*300<Q(".64")
    assert Q("150.9")+Q("0.0000001")*300<151
    pv=center8(V)
    return dict(
        r1=rr,r2=ss,
        u=rho(U,d,".32"),pu=rho(center8(U),8*d,".039"),
        q=rho(17*ue,20*d,".27"),pq=rho(17*center8(ue),160*d,".00066"),
        v=fro(V,d,"150.9"),pv=less(f2(pv.T@pv),8*d,4,".639"))

def finish():
    assert Q(".936")**2>Q(7,8)
    assert (1-Q(".64")*Q(".936"))*(1-Q(".001"))>Q(".001")*151*Q(".936")
    a=Q("1.1")*(Q(".039")+Q("1.75")*Q(".00066"))+Q(".001")
    b=Q("1.1")*(Q(".32")+Q("1.75")*Q(".27"))+Q(".001")
    remainder=lambda r:Q(".288")*r*r+Q("0.00000001")*r
    assert a/(1-Q(".64")*Q(".936"))<Q(".114")
    assert a+Q(".64")*remainder(Q(".114"))<Q(".049")
    assert b+151*remainder(Q(".049"))<Q(".98")
    return [float(a),float(b),float(b+151*remainder(Q(".049")))]

def certify(version):
    name="L46_model"+version+".py"
    assert version in ("1","2")
    raw=Path(name).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==json.loads(Path("reviewed.json").read_bytes())[name]
    if version=="1":
        import L46_model1 as mod
    else:
        import L46_model2 as mod
    x=np.loadtxt("panels/train.csv",delimiter=",",skiprows=1)
    assert x.shape==(43,12)
    y=x[:,4:].copy()
    x=x[:,:4].copy()
    train=mod._features(x)
    c0,k0=mod._kernels(train,train,.95,.55,1.)
    B=c0+np.kron(np.eye(n),.12**2+.045**2*np.eye(8))
    H=k0+.11**2*np.eye(n)
    queries=[mod._kernels(mod._features(t[None,:]),train,.95,.55,1.) for t in x]
    C,K=[np.vstack(z) for z in zip(*queries)]
    ident=sha(x,y,B,H,C,K)
    # Compare formula on real rows and a fixed set of changes to the binary64 source.
    # This is a spot check, separate from the integer certificate.
    rng=np.random.default_rng(389505)
    tests=[]
    for j in range(12):
        step=rng.standard_normal(y.shape)
        queries=(y,) if j==0 else (y+step/np.linalg.norm(step),y-step/np.linalg.norm(step))
        for q in queries:
            rawcurve=(C@np.linalg.solve(B,q.ravel())).reshape(n,8)
            level=train[-1]+K@np.linalg.solve(H,mod._strength(q)-train[-1])
            test=rawcurve+.85*(level-mod._strength(rawcurve))[:,None]
            fit=mod.build(x,q)[0]
            observed=np.vstack([fit(t) for t in x])
            tests.append(float(np.max(abs(observed-test))))
    assert max(tests)<1e-8
    print(version,ident,"test difference",max(tests),flush=True)
    b,h,c,k=map(dy,(B,H,C,K))
    pc=160*c-17*rep(sum8(c))
    W0=eye(n).repeat(8,axis=1)*(d//8)
    W1=gradient(y)
    assert (W0.sum(axis=1)==d).all() and (W1.sum(axis=1)==d).all()
    summary=dict(version=version,coefficient_digest=ident,inputs_checked=len(tests),largest_test_difference=max(tests),
                 inverse_B=inverse_bound(b,B,5000),inverse_H=inverse_bound(h,H,300))
    for nm,W in (("average",W0),("gradient",W1)):
        summary[nm]=verify(c,b,k,h,pc,W)
        print(nm,summary[nm],flush=True)
    summary["bounds"]=finish()
    out=Path("real-case-"+version+".json")
    data=(json.dumps(summary,indent=1,allow_nan=False)+"\n").encode("ascii")
    if not out.exists():
        with out.open("xb") as f:f.write(data)
    assert out.read_bytes()==data
    print("Established for real map with computed, frozen matrices.",version,summary["bounds"])
if __name__=="__main__":
    if not __debug__:raise RuntimeError("assertions must be enabled")
    for ver in sys.argv[1:]:certify(ver)
