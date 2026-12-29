"""Cross-check the six representative historical readings before using other months."""
from pathlib import Path
import json,hashlib
import numpy as np

def compare():
    z=json.loads(Path("check-notes.json").read_bytes())
    base=z["train"];total=z["all_days"];extra=z["extra"];late=z["late"]
    pairs=[
      (total["X1"]["base"],.7465,.000051),(total["X1"]["equal"],.5639,.000051),
      (base["X2"]["D"],[-.02862,-.02688],.0000051),(base["X2"]["C"],[.07189,.10603],.0000051),
      (extra["X2"]["D"],[.00968,-.03397],.0000051),
      (total["X3"]["both"]["WD"],-.18636,.0000051),
      ([total["X3"]["both"][v] for v in ("n","negative")],[186,146],0),
      ([late["X4"][k]["n"] for k in ("low","high")],[194,39],0),
      ([late["X4"][k]["A"] for k in ("low","high")],[2.167,1.018],.00051),
      ([late["X5"][k]["A"] for k in ("early","late")],[.112,.034],.00051),
      ([late["X6"][k]["win"] for k in ("night","day")],[52+23,6],0),
      ([late["X6"][k]["n"] for k in ("night","day")],[64+31,62],0)]
    for v,q,h in pairs:
        assert np.allclose(v,q,atol=h,rtol=0),(v,q)
    print("Checked",sum(np.size(p[0]) for p in pairs),"selected numbers against second-round notes")
def check(path):
    z=json.loads(path.read_bytes())
    for name,h in z["sha256"].items():
        assert Path(name).name==name
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h,name
    print("Verified",len(z["sha256"]),"fixed files")
if __name__=="__main__":
    compare()
    if Path("seasons-lock.json").exists():check(Path("seasons-lock.json"))
