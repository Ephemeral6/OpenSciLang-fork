"""A later, sealed comparison. Needs the original B.csv only after all 24 students close."""
import json,hashlib,sys
from pathlib import Path
import numpy as np
def clean(a):
    return a-a.mean(-1,keepdims=True)
def compare(x,y,z):
    f=((x-z)**2).mean(-1)
    g=((y-z)**2).mean(-1)
    return dict(first=float(f.mean()),second=float(g.mean()),wins=int(sum(f<g)),ties=int(sum(f==g)),
                losses=int(sum(g<f)),gain=float(1.-f.mean()/g.mean()) if g.mean()>0 else None,
                first_pass=bool(g.mean()>0 and f.mean()<=.99*g.mean() and sum(f<g)>12),
                second_pass=bool(f.mean()>0 and g.mean()<=.99*f.mean() and sum(g<f)>12),
                differences=(f-g).tolist())
def test():
    a=np.zeros((24,8))
    b=np.ones_like(a)
    assert compare(a,b,a)["first_pass"] and compare(a,b,b)["second_pass"]
    assert not compare(a,a,b)["first_pass"] and compare(a,a,b)["ties"]==24
    a[:12]=1.
    assert not compare(a,b,np.zeros_like(a))["first_pass"]
    assert np.max(abs(clean(a)))==0.
    print("Control cases passed.")
def score(path):
    d=json.loads(Path("extension.json").read_bytes())
    raw=Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==json.loads(Path("panels.json").read_bytes())["B"]["sha256"]
    a=np.loadtxt(path,delimiter=",",skiprows=1)
    x=np.loadtxt("panels/B.csv",delimiter=",",skiprows=1,usecols=(0,1,2,3))
    assert a.shape==(24,12) and np.array_equal(x,a[:,:4])
    y=a[:,4:]
    result={}
    for k in ("L21","L26"):
        z=np.array(d["boundaries"][k]["forecasts"])
        assert z.shape==(3,2,24,8)
        result[k]={}
        for j,name in enumerate(("main","other")):
            result[k][name]={}
            for i,variant in [(1,"unbounded"),(2,"cut")]:
                f,g=z[0,j],z[i,j]
                result[k][name][variant]=dict(whole=compare(f,g,y),shape=compare(clean(f),clean(g),clean(y)))
        print(k,result[k]["main"]["unbounded"]["whole"])
    primary=[result[k]["main"]["unbounded"]["whole"] for k in result]
    result["both_original"]=all(v["first_pass"] for v in primary)
    result["both_unbounded"]=all(v["second_pass"] for v in primary)
    text=(json.dumps(result,ensure_ascii=False,allow_nan=False,indent=1)+"\n").encode("utf8")
    f=Path("later.json")
    if not f.exists():
        with f.open("xb") as g:g.write(text)
    assert f.read_bytes()==text
if __name__=="__main__":
    test()
    if sys.argv[1:]==["test"]:pass
    elif len(sys.argv)==3 and sys.argv[1]=="score":score(sys.argv[2])
    else:raise ValueError("test or score file")
