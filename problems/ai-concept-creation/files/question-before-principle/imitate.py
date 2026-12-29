"""Train numerical copies of the fixed P1 predictor. Do not inspect its terms.
This is an additional comparison. See imitation-plan.md.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from audit import rows,windows,ordinary,program,scalars,load


def inputs(matrix,i,j):
    t,h,f=zip(*windows(matrix,i,j))
    return dict(t=np.array(t),x=np.stack(h).reshape(len(h),-1),
                last=np.zeros(len(h))),h,f


def learners(train,test):
    methods=ordinary(train,test)
    del methods["recent"]
    return methods


def errors(d,y,imit,orig,t,keep):
    n=int(keep.sum())
    if not n:
        return dict(n=0)
    d,y,imit,orig,t=[u[keep] for u in (d,y,imit,orig,t)]
    ed,ei,eo=[(v-y)**2 for v in (d,imit,orig)]
    gap=(imit-d)**2
    interaction=2*(imit-d)*(d-y)
    assert np.allclose(ei-ed,gap+interaction)
    return dict(n=n,donor=float(ed.mean()),imitation=float(ei.mean()),
      same_estimator_true_labels=float(eo.mean()),signed_change=float((ei-ed).mean()),
      copy_loss=float(gap.mean()),interaction=float(interaction.mean()),
      donor_closer=int((ed<ei).sum()),imitator_closer=int((ed>ei).sum()),
      ties=int((ed==ei).sum()),indices=t.tolist())


def main(root):
    a=rows(root,0)
    b=rows(root,1)
    donor=program("P1_final.py",a[:240])
    tr,h,f=inputs(a,0,240)
    tr["y"]=scalars(donor[2],h)
    val,hv,_=inputs(a,240,288)
    answer=scalars(donor[2],hv)
    dev={k:float(((v-answer)**2).mean()) for k,v in learners(tr,val).items()}
    best=min(dev,key=dev.get)
    labelled=dict(tr,y=scalars(donor[0],f))
    threshold=.5*labelled["y"].std()
    out={"development_copy_loss":dev,"selected":best,"threshold":float(threshold)}
    for name,site in (("A",a),("B",b)):
        ev,hx,fx=inputs(site,288,432)
        model=learners(tr,ev)
        yhat=model[best]
        direct=learners(labelled,ev)[best]
        d=scalars(donor[2],hx)
        y=scalars(donor[0],fx)
        index=ev["t"]
        use=np.abs(yhat-d)>=threshold
        out[name]={"full":errors(d,y,yhat,direct,index,np.ones(len(d),dtype=bool)),
                "disagreements":errors(d,y,yhat,direct,index,use),
                "fraction":float(use.mean()),"copy_with_mean":float(np.mean((d-tr["y"].mean())**2)),
                "imitations":yhat.tolist(),"direct":direct.tolist()}
    return out


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("../../../qbo-disruptions/files"))
    print(json.dumps(main(p.parse_args().root),indent=1,allow_nan=False))
