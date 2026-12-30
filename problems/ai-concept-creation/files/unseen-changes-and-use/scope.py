"""Source-informed follow-up, specified only after the A/B scoring."""
from pathlib import Path
import hashlib,ast,json,math
import numpy as np
import experiment as E
def structure(version):
    tree=ast.parse(Path("L41_model"+str(version)+".py").read_bytes())
    return {r.name:ast.dump(r) for r in tree.body if isinstance(r,ast.FunctionDef)}
def run():
    a,b=structure(1),structure(2)
    common=sorted(k for k in a.keys()&b.keys() if a[k]==b[k])
    assert common==sorted(["_shape_fit","_static_terms","_integrals","_level_cov","_similarity","_level_terms","_coordinates"])
    t=E.training(1)
    y=t[:,4:].copy()
    p=np.array(E.read("probe-L41.json")["gain"]["projection"]).reshape(y.shape)
    out={"identical":common,"panels":{}}
    for site in "AB":
        c=E.panel(site)
        match=(c[:,None,2:4]==t[None,:,2:4]).all(2).any(1)
        old,new,ctrl=[],[],[]
        for multiple in (0.,1.,2.):
            z=np.column_stack((t[:,:4],y-multiple*p))
            o=E.predict("L41",1,z,c[:,:4])[0]
            u,v=E.predict("L41",2,z,c[:,:4])
            assert abs(o-v).max()<1e-10
            assert abs((u-v)-(u-v).mean(1,keepdims=True)).max()<1e-10
            assert np.all(abs(o[~match]-u[~match])<1e-10)
            old.append(o)
            new.append(u)
            ctrl.append(v)
        d=np.array(new)-c[:,4:]
        loss=(d*d).mean(2)
        orig=np.array(old[0])-c[:,4:]
        gain=loss[1]-loss[0]
        result={"in_group":match.tolist(),"groups":int(match.sum()),
                "changed":int((abs(new[0]-old[0]).max(1)>1e-8).sum()),
                "level_only_gap":float(abs(E.transform(new[0])-E.transform(old[0])).max()),
                "maximum_old_minus_control":float(np.max(abs(np.array(old)-np.array(ctrl)))),
                "old":float(np.mean(orig*orig)),"revised_losses":loss.mean(1).tolist(),
                "revised_by_case":loss.T.tolist(),"level_loss":(d.mean(2)**2).mean(1).tolist(),
                "win_tie_loss":[int((gain>1e-8).sum()),int((abs(gain)<=1e-8).sum()),int((gain< -1e-8).sum())],
                "leave_one_gain":[float(1.-np.delete(loss[0],i).mean()/np.delete(loss[1],i).mean()) for i in range(len(c))]}
        check=E.read("later-L41.json")[site]
        assert np.max(np.abs(loss.mean(1)-check["revised"]))<1e-10
        out["panels"][site]=result
        print(site,{k:v for k,v in result.items() if not isinstance(v,list) or len(v)<=3},min(result["leave_one_gain"]),max(result["leave_one_gain"]))
    f=Path("scope.json")
    content=(json.dumps(out,indent=1,allow_nan=False)+"\n").encode("ascii")
    if not f.exists():
        with f.open("xb") as g:g.write(content)
    assert f.read_bytes()==content
if __name__=="__main__":run()
