"""Deferred scoring for prelocated directions. 'test' touches no held-out responses."""
from pathlib import Path
import hashlib,sys,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
import experiment as E
from probe import save,interfaces
def compare(a,b,y):
    assert a.shape==b.shape==(3,len(y))
    drift=float(abs(a[1:]-a[0]).max())
    initial=[float(np.mean((q-y)**2)) for q in a]
    revised=[float(np.mean((q-y)**2)) for q in b]
    gains=[1-revised[0]/u if u>0. else None for u in revised[1:]]
    return dict(initial=initial,revised=revised,gains=gains,old_max=drift,
                pass_domain=(drift<=1.e-7 and all(u>0 and revised[0]<=.90*u for u in revised[1:])))
def test():
    y=np.ones(8)
    old=np.zeros((3,8))
    v=old.copy()
    v[0]=y
    assert compare(old,v,y)["pass_domain"]
    assert not compare(old,old,y)["pass_domain"]
    v[2]=y
    assert not compare(old,v,y)["pass_domain"]
    v[2]=0.
    old[1]=y
    assert not compare(old,v,y)["pass_domain"]
    print("Positive, equality, reversal and old-change controls passed.")
def external(tag,folder):
    r=E.read("probe-"+tag+".json")
    assert tag==r["tag"] and r["second_method"]==0
    if not r["gain"]["passes"]:
        print(tag,"does not meet gain criteria")
        return
    y=E.training(1)[:,4:].ravel()
    p=np.array(r["gain"]["projection"])
    result={}
    for k in ("A","B"):
        d=E.panel(k,folder)
        u=d[:,:4]
        z=d[:,4:].ravel()
        def replay(stage):
            f=interfaces(tag,stage)(u)
            return np.array([f(y-j*p) for j in range(3)])
        result[k]=compare(replay(1),replay(2),z)
    result["both"]=all(result[k]["pass_domain"] for k in ("A","B"))
    print(tag,result)
    save("later-"+tag+".json",result)
if __name__=="__main__":
    test()
    if sys.argv[1:]==["test"]:pass
    elif len(sys.argv)>=4 and sys.argv[1]=="external":
        for tag in sys.argv[3:]:external(tag,Path(sys.argv[2]))
    else:raise ValueError("test or external panel_directory tags")
