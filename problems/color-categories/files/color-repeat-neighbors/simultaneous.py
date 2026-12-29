"""Sharp simultaneous bounds on within-ID switch rates, fixed graph."""
from collections import Counter,defaultdict
from fractions import Fraction as F
from pathlib import Path
import sys

from neighbors import read,connections,probs,tv,mismatch,save
from joint import components
from exact import solve,checks


def evaluate(data,pairs,by_id):
    deg=Counter(u for ids in pairs.values() for u in ids)
    weighted=defaultdict(dict)
    tot=F(0)
    upper=lower=R=F(0)
    for edge,users in pairs.items():
        l,r=edge
        for u in users:
            w=F(1,len(deg)*deg[u]) if by_id else F(1,len(pairs)*len(users))
            tot+=w
            p,q=probs(data[l][u]),probs(data[r][u])
            low=tv(p,q)
            high=1-sum(max(0,v+q.get(k,0)-1) for k,v in p.items())
            ref=mismatch(p,q)
            assert low<=ref<=high
            R+=w*ref
            if low==high:
                upper+=w*high
                lower+=w*low
            else:
                weighted[u][edge]=w
    assert tot==1
    grid_low=lower
    grid_high=upper
    count=bad_low=bad_high=maxsize=states=steps=0
    for u,edges in weighted.items():
        for adj in components(edges):
            ps={k:probs(data[k][u]) for k in adj}
            costs={e:w for e,w in edges.items() if e[0] in adj}
            a=sum(w*tv(ps[i],ps[j]) for (i,j),w in costs.items())
            b=sum(w*(1-sum(max(0,v+ps[j].get(k,0)-1) for k,v in ps[i].items()))
                  for (i,j),w in costs.items())
            x,y,n,piv=solve(ps,costs)
            assert a<=x<=y<=b
            count+=1
            bad_low+=int(a<x)
            bad_high+=int(y<b)
            grid_low+=a
            grid_high+=b
            lower+=x
            upper+=y
            states+=n
            steps+=piv
            maxsize=max(maxsize,len(ps))
    assert lower<=R<=upper
    return dict(active_components=count,max_active=maxsize,states=states,pivots=steps,
                min_obstructions=bad_low,max_obstructions=bad_high,
                uncoupled_lower=float(grid_low),uncoupled_upper=float(grid_high),
                joint_lower=float(lower),joint_upper=float(upper),R=float(R),
                min_penalty=str(lower-grid_low),max_penalty=str(grid_high-upper),
                exact_lower=str(lower),exact_upper=str(upper))


def run(src,out):
    checks()
    keys,coords,distance,rank,data,report=read(src)
    results=[]
    for name,k in [("primary",10),("k5",5),("k20",20),("k40",40),("mutual",10),
                   ("exact2",10),("id_weight",10),("all",599)]:
        pairs=connections(data,rank,k,name=="mutual",name=="exact2")
        rec=evaluate(data,pairs,name=="id_weight")
        print(name,rec["active_components"],rec["max_active"],rec["min_penalty"],
              rec["max_penalty"],rec["joint_lower"],rec["joint_upper"],flush=True)
        results.append(dict(mode=name,**rec))
        save(out,"simultaneous",results)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]),Path(sys.argv[2]))
