"""Adapter/replay only. Run on already inspected sources. No A/B/C outcomes are used."""
import sys,json,re
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import directions as T
import experiment as E
def save(filename,obj):
    data=(json.dumps(obj,indent=1,ensure_ascii=False,allow_nan=False)+"\n").encode("utf8")
    p=Path(filename)
    if not p.exists():
        with p.open("xb") as f:f.write(data)
    assert p.read_bytes()==data,p
def interfaces(tag,s,arm=0):
    name=tag+"_model"+str(s)+".py"
    mod=E.get_code(name)["build"]
    x=E.training(1)[:,:4]
    def adapt(q):
        def table(y):
            f=mod(x.copy(),np.asarray(y,dtype=float).reshape(-1,8).copy())[arm]
            return E.responses(f,q).ravel()
        return table
    return adapt
def queries():
    b=np.loadtxt("panels/B.csv",skiprows=1,delimiter=",",usecols=(0,1,2,3))
    q=np.vstack([E.training(3)[:,:4],b])
    assert q.shape==(79,4)
    return q
def learn(tag,arm=0):
    assert re.fullmatch(r"L(?:21|[34][1-6])",tag)
    sample=E.training(1)
    y=sample[:,4:].flatten()
    site=sample[:,:4]
    first=interfaces(tag,1)
    second=interfaces(tag,2,arm)
    a=T.jacobian(first(site),y)
    b=T.jacobian(second(site),y)
    return y,first,second,a,b
def run(tag,arm=0):
    checks=T.controls()
    y,f,g,a,b=learn(tag,arm)
    # Finish the readout in both directions before asking about other sites.
    locations=[T.locate(v,w,y) for v,w in [(a,b),(b,a)]]
    query=queries()
    u=f(query)
    v=g(query)
    out=dict(controls=checks,tag=tag,second_method=arm,step=T.STEP)
    for (r,change),old,new,k in zip(locations,(u,v),(v,u),("gain","loss"),strict=True):
        r["passes"]=False
        if change!=None:
            detail,raw=T.verify(y,change,old,new)
            r.update(detail)
            # The following is for descriptive outcomes only, never for discovery.
            j=slice(49*8,55*8)
            truth=E.panel("v2")[:,4:].ravel()
            methods={"original":[old(y),new(y)],**raw}
            r["v2"]={n:[float(np.mean((z[j]-truth)**2)) for z in q] for n,q in methods.items()}
        out[k]=r
        print(tag,arm,k,r["null"],r["active"],r["passes"],r.get("v2"),flush=True)
    name="probe-"+tag+("-other" if arm else "")+".json"
    save(name,out)
if __name__=="__main__":
    for k in sys.argv[1:]:
        run("L21",1) if k=="control" else run(k)
