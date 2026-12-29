"""Two cases chosen from source inspection before checking external outcomes."""
from pathlib import Path
import json
import numpy as np
import experiment as E,assess as A

def check():
    train=E.training(3)
    cal=A.calibration(E.ORIGINS)
    registry=E.read("random.json")["groups"]
    scores=E.read("outcomes.json")["data"]["3"]
    out={}
    for name,arm in (("L45","G"),("L46","F")):
        assert registry[name]["mentor"]=="R1" and registry[name]["arm"]==arm
        d=E.get_code(name+"_model3.py")
        x=train[:,:4].copy()
        y=train[:,4:].copy()
        main,ctrl=d["build"](x,y)
        if name=="L46":
            z=d["_features"](x)
            ctrl=d["_fit"](z,y,cutoff=0.)
        out[name]={}
        for site in ("A","B","C"):
            panel=E.panel(site)
            a,b=panel[:,:4],panel[:,4:]
            observed=E.responses(main,a)
            cut=E.responses(ctrl,a)
            if name=="L46":
                check=E.responses(d["_fit"](z,y,cutoff=1.5),a)
                assert np.max(np.abs(check-observed))<=1.e-10
            values={}
            for k,pred in (("original",observed),("without",cut)):
                q=A.record(b,pred,cal)
                values[k]=dict(mse=q["mse"],shape=q["shape_mse"],peer=A.total(q,cal,"R1"))
            values.update(distance=float(np.mean((cut-observed)**2)**.5),cut=cut.tolist())
            original=values["original"]
            v=scores[site][name]
            for k in ("mse","peer"):
                assert abs(original[k]-v[k])<1.e-10
            assert abs(original["shape"]-v["shape_mse"])<1.e-10
            if name=="L45":assert abs(values["without"]["peer"]-v["ablation"])<1.e-10
            out[name][site]=values
            print(name,site,original,values["without"],values["distance"])
    b=(json.dumps(out,indent=1,allow_nan=False)+"\n").encode("ascii")
    f=Path("without-cards.json")
    if not f.exists():
        with f.open("xb") as g:g.write(b)
    assert f.read_bytes()==b
if __name__=="__main__":check()
