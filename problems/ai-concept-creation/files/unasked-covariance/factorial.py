"""Post hoc two-factor diagnostic separating activity and covariance signs.
No model selection, no data outside the first 7200 rows. See beyond.zh.md for the initial pair."""
import json,sys
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from beyond import analytic,signals,methods,functions,view
from trial import load,build,predict

def quartet():
    pos,neg,_=analytic()
    earlier=np.array([.5,100.,0.,.5,100.,0.])
    base=None
    cases={}
    for v,north in [(1,pos),(-1,neg)]:
        for l in (1,-1):
            a=north.copy()
            changes=6 if v==l else (12 if l==1 else 0)
            # At times 1..12 exactly one He sign flips. Its squared jump equals 1.
            for j,col in enumerate((0,3)):
                lev=.5
                for i in range(15):
                    if 1<=i<=12 and int(i>changes)==j:
                        lev=-lev
                    a[i,col]=lev
            assert np.array_equal(a[0],a[-1]) and np.array_equal(a[0],earlier)
            b=np.vstack([earlier,a])
            L,V=signals(b)
            assert l*L>0 and v*V>0
            scales=np.sum(np.diff(b,axis=0)**2,axis=1)
            assert scales.sum()==22 and np.isclose(L*l,6/15)
            table=view(a,functions())
            if base is None:
                base=(table,scales)
            else:
                assert np.array_equal(base[1],scales)
                assert np.array_equal(base[0],table)
                assert base[0][:12].tobytes()==table[:12].tobytes()
            cases[(v,l)]=b
    return cases,base

def run():
    x=build()[:7200]
    cases,(table,scales)=quartet()
    programs=methods()
    ans=dict(answers=table.tolist(),squared_step=scales.tolist(),observations={},outputs={})
    for (v,l),b in cases.items():
        ans["observations"][str((v,l))]=dict(block=b.tolist(),LV=list(signals(b)))
    for i in (7200,7140):
        for k,name in enumerate(("q","r")):
            m=load("Z3_"+name,"measure")
            cols={}
            for label,fn in programs.items():
                results=[]
                for b in cases.values():
                    h=x[:i-5].copy()
                    h[-16:,:6]=b
                    h[-16:,6:]=1
                    results.append(predict(fn,h,m,k))
                cols[label]=[row[0] for row in results]
                assert np.ptp(np.array(results)[:,1])<1.e-12
            assert max(np.ptp(cols[t]) for t in ("first","without"))<1.e-12
            ref=cols["without"][0]
            v=np.asarray(cols["second"])-ref
            np.testing.assert_allclose(v,[v[0],0.,0.,-v[0]],rtol=1.e-10,atol=1.e-12)
            assert abs(v[0])>1.e-6
            ans["outputs"][str(i)+name]=cols
            print(i,name,cols)
    Path("factorial.json").write_text(json.dumps(ans,allow_nan=False,indent=1)+"\n",encoding="ascii")
    return ans

if __name__=="__main__":run()
