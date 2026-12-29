"""Numerical interface for the multi-author panel. No inference services.
Run only on reviewed sources in an isolated directory. This file is NOT a sandbox.
"""
from pathlib import Path
import argparse,ast,hashlib,io,json,math,re
import numpy as np

FIXED="log_kernel_1_0.1"
ORIGINS=tuple("R"+str(j) for j in range(1,7))
PARTS=("train","v1","v2","A","B","C")


def read(path):return json.loads(Path(path).read_bytes())


def digest(raw):return hashlib.sha256(raw).hexdigest()


def panel(name,folder=Path("panels")):
    if name not in PARTS:raise ValueError(name)
    key=read("panels.json")[name]
    buf=(folder/(name+".csv")).read_bytes()
    if digest(buf)!=key["sha256"]:raise ValueError("input digest mismatch")
    a=np.loadtxt(io.BytesIO(buf),delimiter=",",skiprows=1)
    assert a.shape==(key["n"],12) and np.isfinite(a).all()
    return a


def training(stage):
    assert 1<=stage<=3
    return np.vstack([panel(k) for k in PARTS[:stage]])


def transform(y):
    return y-y.mean(axis=1,keepdims=True)


def baselines(train,x):
    tx=train[:,:4]
    y=train[:,4:]
    mu=y.mean(0)
    out={"mean":np.tile(mu,(len(x),1))}
    for setting in ("linear","log"):
        def apply(z):
            return np.column_stack([np.log(z[:,:3]),z[:,3]]) if setting=="log" else z.copy()
        raw=apply(tx)
        tx0=raw.mean(0)
        std=np.where(raw.std(0)==0,1.,raw.std(0))
        u=(raw-tx0)/std
        v=(apply(x)-tx0)/std
        train_dist=((u[:,None]-u[None])**2).sum(2)
        dist=((v[:,None]-u[None])**2).sum(2)
        ix=dist.argsort(axis=1,kind="stable")
        for n in (1,3,7):
            out[f"{setting}_nn_{n}"]=y[ix[:,:n]].mean(1)
        for lam in (.1,1,10):
            w=np.linalg.solve(u.T@u+lam*np.eye(4),u.T@(y-mu))
            out[f"{setting}_ridge_{lam}"]=mu+v@w
        for width in (.5,1,2):
            K=np.exp(-train_dist/(2*width*width))
            kernel=np.exp(-dist/(2*width*width))
            for lam in (.01,.1):
                w=np.linalg.solve(K+lam*np.eye(len(tx)),y-mu)
                out[f"{setting}_kernel_{width}_{lam}"]=mu+kernel@w
    assert len(out)==25 and FIXED in out
    return out


def get_code(source):
    if not re.fullmatch(r"[A-Za-z0-9]+_(model[123]|question)\.py",source):
        raise ValueError("filename")
    data=Path(source).read_bytes()
    if digest(data)!=read("reviewed.json").get(source):
        raise ValueError("source not approved")
    tree=ast.parse(data)
    for node in ast.walk(tree):
        if isinstance(node,ast.Import):
            assert all(a.name in ("numpy","math") for a in node.names)
        assert not isinstance(node,(ast.ImportFrom,ast.Global))
        if isinstance(node,ast.Name):
            assert node.id not in ("open","exec","compile","input","eval","globals","locals",
                   "getattr","setattr","__import__","vars","breakpoint","help")
        if isinstance(node,ast.Attribute):
            assert not node.attr.startswith("__")
    namespace={}
    exec(compile(tree,source,"exec"),namespace)
    return namespace


def frozen(x):
    v=x.copy()
    v.flags.writeable=False
    return v


def responses(fn,X):
    vals=[np.asarray(fn(frozen(x)),dtype=float).copy() for x in X]
    result=np.stack(vals)
    if result.shape!=(len(X),8) or not np.isfinite(result).all():
        raise ValueError("curve response is not finite and eight dimensional")
    return result


def predict(tag,stage,train,X):
    fn=get_code(tag+"_model"+str(stage)+".py")["build"]
    methods=fn(train[:,:4].copy(),train[:,4:].copy())
    if len(methods)!=2:raise ValueError("need two functions")
    return tuple(responses(g,X) for g in methods)


def measure(tag,y):
    fun=get_code(tag+"_question.py")["measure"]
    z=np.asarray([float(fun(frozen(v))) for v in y])
    if z.shape!=(len(y),) or not np.isfinite(z).all():raise ValueError("invalid question")
    return z


def mse(a,b):return float(np.mean((a-b)**2))


def describe(y,p):
    return dict(mse=mse(p,y),average_level=mse(p.mean(1),y.mean(1)),
                shape_mse=mse(transform(p),transform(y)),mae=float(np.abs(y-p).mean()))


def feedback(tag,stage):
    if stage not in (1,2):raise ValueError("no feedback on held-out sites")
    train=training(stage)
    val=panel("v"+str(stage))
    x,y=val[:,:4],val[:,4:]
    p,a=predict(tag,stage,train,x)
    ref=baselines(train,x)[FIXED]
    info=dict(n=len(y),predict=describe(y,p),ablate=describe(y,a),ordinary=describe(y,ref))
    if tag in ORIGINS:
        z=measure(tag,training(1)[:,4:])
        if z.std()<=1.e-6:raise ValueError("constant outcome")
        info["initial_sd"]=float(z.std())
        info["own_measure_mse"]={k:mse(measure(tag,u),measure(tag,y)) for k,u in
                  [("predict",p),("ablate",a),("ordinary",ref)]}
    return info


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("stage",choices=(1,2),type=int)
    p.add_argument("tags",nargs="+")
    a=p.parse_args()
    for k in a.tags:
        print(k,json.dumps(feedback(k,a.stage),allow_nan=False,separators=(",",":")),flush=True)
