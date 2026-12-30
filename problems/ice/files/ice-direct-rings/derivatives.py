"""Central differences on disturbed poses and invariance controls."""
from pathlib import Path
from time import perf_counter,process_time
import sys
import numpy as np
from energy import pose,rigid,evaluate
from rings import load,inputs,edges,cycles,propose,write_csv


def check(root,out):
    rng=np.random.default_rng(5841)
    data=[]
    start,cpu=perf_counter(),process_time()
    out.mkdir(exist_ok=True,parents=True)
    for tag,path in inputs(root).items():
        x=load(path)
        e,t,f=evaluate(x)
        assert max(t,f)<.01
        if tag in ("n12","n20"):
            target=-492.90824 if tag=="n12" else -872.98875
            assert abs(e-target)<.0003
        g=edges(x)
        ring=next(p for p in cycles(g) if len(p)==6)
        y,_=propose(x,g,ring)
        a=evaluate(y)[0]
        b=evaluate(y[::-1, [0,2,1]]+np.array([.8,1.25,-2.7]))[0]
        assert abs(a-b)<1.e-7
        for locked in [True,False]:
            m=len(x)*(3 if locked else 6)
            v=rng.normal(0,.025,m)
            o=y[:,0]
            conf=rigid(y)
            def fn(v):
                return pose(o,conf,v,locked)
            r=fn(v)
            bad=[]
            for j in range(12):
                delta=np.zeros(m)
                projection=rng.normal(size=3*len(x))
                loc=0 if locked or j%2 else 3*len(x)
                delta[loc:loc+len(projection)]=projection/np.linalg.norm(projection)
                h=2.e-5
                deriv=(fn(v+h*delta)[0]-fn(v-h*delta)[0])/(2*h)
                analytic=r[1]@delta
                bad.append(abs(deriv-analytic))
            assert max(bad)<1.e-4
            data.append(dict(tag=tag,rotations_only=int(locked),directions=len(bad),
                             max_derivative_difference=max(bad),
                             invariance_error=abs(a-b)))
    write_csv(out/'gradients.csv',data)
    print("directions",sum(y['directions'] for y in data),
          "max",max(y['max_derivative_difference'] for y in data),
          "invariance",max(y['invariance_error'] for y in data),
          "wall",perf_counter()-start,"CPU",process_time()-cpu)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    check(*map(Path,sys.argv[1:3]))
