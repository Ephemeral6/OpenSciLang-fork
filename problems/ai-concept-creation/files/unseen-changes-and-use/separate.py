"""Which new questions separate two detail choices under exactly the old reports?
Use with the already checked submissions and matched.csv in the same directory."""
import csv,json,math
from pathlib import Path
import numpy as np
import experiment as E
def main():
    master=E.read("unseen.json")
    readings={}
    with Path("matched.csv").open(encoding="ascii") as f:
        for site,author,anchor,source,i,*y in list(csv.reader(f))[1:]:
            if site=="C" or author not in E.ORIGINS[:4] or source not in ("early","late"):continue
            key=(site,author,anchor,source)
            rows=readings.setdefault(key,[])
            assert len(rows)==int(i)
            rows.append(list(map(float,y)))
    y=E.training(1)[:,4:]
    refs={site:E.panel(site)[:,4:] for site in "AB"}
    scales={k:E.measure(k,y).std() for k in [*E.ORIGINS,*E.read("random.json")["groups"]]}
    q={k:E.get_code(k+"_question.py")["measure"] for k in scales}
    def values(t,l):return np.array([float(q[t](np.array(v,copy=True))) for v in l])
    result={}
    for k in scales:
        allrows=[]
        blocks={}
        for site in "AB":
            truth=values(k,refs[site])
            for anchor in ("early","late"):
                side=[]
                for t in E.ORIGINS[:4]:
                    a,b=[values(k,readings[(site,t,anchor,z)]) for z in ("early","late")]
                    v=np.stack((abs(b-a)/scales[k],((truth-a)/scales[k])**2,((truth-b)/scales[k])**2),axis=1)
                    side.extend(v)
                    if k not in E.ORIGINS:
                        m=master["tests"][site][t][anchor]
                        assert abs(v[:,1].mean()-m["early"][k])<1.e-10
                        assert abs(v[:,2].mean()-m["late"][k])<1.e-10
                a=np.asarray(side)
                blocks[site+"-"+anchor]=dict(n=len(a),changed=int(sum(a[:,0]>1.e-8)),loss=a[:,1:].mean(0).tolist())
                allrows.extend(a)
        allrows=np.array(allrows)
        assert len(allrows)==272
        result[k]=dict(per=blocks,n=len(allrows),changed=int(sum(allrows[:,0]>1.e-8)),maximum=float(allrows[:,0].max()),
                better=int(sum(allrows[:,1]-allrows[:,2]>1.e-8)),worse=int(sum(allrows[:,2]-allrows[:,1]>1.e-8)))
    assert all(result[k]["maximum"]<1.e-8 for k in E.ORIGINS)
    for k,v in master["instruments"].items():
        print(k,[(t,result[t]["changed"],result[t]["better"],result[t]["worse"]) for t in v])
    out=Path("separate.json")
    b=(json.dumps(result,indent=1,allow_nan=False)+"\n").encode("ascii")
    if not out.exists():
        with out.open("xb") as f:f.write(b)
    assert out.read_bytes()==b
if __name__=="__main__":main()
