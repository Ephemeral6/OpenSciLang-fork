"""Host derivation inspired by S1, S2, S3 and S6, not a replay of their scripts.
Uses first feedback and S3 second answers. Does not read the second answer key."""
from fractions import Fraction as F
import csv,json,itertools,sys,math
from pathlib import Path
from bisect import bisect_left
def rows(p):
    with open(p,encoding="utf-8-sig") as g:return [[F(s) for s in r] for r in csv.reader(g) if r]
def select(raw,want):
    # A score increasing with distance cannot have an interior point strictly above both ends.
    order=sorted(raw)
    assert min(b[0]-a[0] for a,b in zip(order,order[1:]))>F(2,10**12)
    candidates=[]
    for field in range(1,34):
        levels=[row[field] for row in order]
        violation=max(levels[i]-max(min(levels[:i]),min(levels[i+1:])) for i in range(1,len(levels)-1))
        if violation<=F(2,10**12):candidates.append(field)
    assert candidates==[want],(candidates,want)
def sample(s):
    a=rows("panel%d.csv"%s)
    truth=rows("truth1.csv" if s==1 else "locked/S3/2/answer2.csv")
    assert len(truth)==36 and len(a)==612
    groups=[]
    for i,(j,z) in enumerate(truth):
        b=a[17*i:17*i+17]
        select(b,int(j))
        groups.append(([(v[0],v[int(j)]) for v in b],z))
    return groups

def setup(first,second,eps):
    # The interval argument uses only order relative to first feedback anchors.
    anchor=[(F(0),F(0))]
    for pairs,t in first:
        a=(t+pairs[0][0])/2
        anchor.extend((y,abs(x-a)) for x,y in pairs)
    anchor.sort()
    level=[a for a,b in anchor]
    assert all(anchor[i][1]<anchor[i+1][1] for i in range(len(anchor)-1))
    pool=[(y,0,r,0,2*eps) for y,r in anchor]
    mask=[]; tracks=[]
    for j,(pairs,t) in enumerate(second,1):
        xs=[x for x,y in pairs]
        # Every y has a lower reference. Start with bounds from all available upper anchors.
        # The case where the last anchor is exceeded is bounded by concavity of inverse.
        feasible=None
        for x,y in pairs:
            ix=bisect_left(level,y)
            assert ix>0
            low=max(F(0),anchor[ix-1][1]-2*eps)
            if ix<len(anchor):high=anchor[ix][1]+2*eps
            else:
                y0,r0=anchor[-2]; y1,r1=anchor[-1]
                high=r1+2*eps+(r1-r0+4*eps)*(y-y1+2*eps)/(y1-y0-2*eps)
            choices=[(x-high-eps,x-low+eps),(x+low-eps,x+high+eps)]
            if feasible is None:feasible=choices
            else:
                feasible=[(max(u,q),min(v,r)) for u,v in feasible for q,r in choices if max(u,q)<=min(v,r)]
            assert feasible
        lo=min(a for a,b in feasible);hi=max(b for a,b in feasible)
        signs=[]
        for x,y in pairs:
            assert hi<x-eps or lo>x+eps,(j,float(lo),float(hi),float(x))
            sign=1 if x>hi else -1
            signs.append(sign)
            pool.append((y,j,x*sign,-sign,eps))
        tracks.append([lo,hi])
        mask.append(signs)
    pool.sort()
    assert all(v[0]-u[0]>2*eps for u,v in zip(pool,pool[1:]))
    return pool,[[0,0]]+tracks,mask
def constraints(pool,eps):
    # On the ordered levels, inverse distances form a concave chain.
    for a,b,c in zip(pool,pool[1:],pool[2:]):
        p=c[0]-b[0]+2*eps
        q=b[0]-a[0]-2*eps
        coeff={};base=F(0)
        for raw,weight in [(a,-p),(b,p+q),(c,-q)]:
            y,j,u,s,r=raw
            base+=weight*u+abs(weight)*r
            if j:coeff[j]=coeff.get(j,0)+weight*s
        yield base,{j:v for j,v in coeff.items() if v}
def upper(track,second,eps):
    def out(j,pairs,target):
        a,b=track[j]
        return max(abs(2*a-pairs[0][0]-target),abs(2*b-pairs[0][0]-target))+eps
    return [out(i,p,t) for i,(p,t) in enumerate(second,1)]
def proof(eps):
    first,second=sample(1),sample(2)
    pool,box,signs=setup(first,second,eps)
    rules=list(constraints(pool,eps))
    trace=[]
    grid=10**18
    for rnd in range(8):
        for base,coeff in rules:
            hi=base+sum(v*box[j][int(v>0)] for j,v in coeff.items())
            assert hi>=0
            for j,v in coeff.items():
                if v>0:
                    x=box[j][1]-hi/v
                    box[j][0]=max(box[j][0],F(math.floor(x*grid),grid))
                else:
                    x=box[j][0]-hi/v
                    box[j][1]=min(box[j][1],F(math.ceil(x*grid),grid))
                assert box[j][0]<=box[j][1]
        w=upper(box,second,eps)
        trace.append([w.index(max(w))+1,float(max(w)),sum(x<=F(1,10**6) for x in w)])
    # Check feasibility of a common increasing convex interpolation with S3 centers.
    cal=[]
    for j,(p,t) in enumerate(second,1):
        center=(p[0][0]+t)/2
        assert box[j][0]<=center<=box[j][1]
        cal.append(center)
    distance=[u+(s*cal[j-1] if j else 0) for y,j,u,s,r in pool]
    assert all(a<b for a,b in zip(distance,distance[1:]))
    for i in range(1,len(pool)-1):
        a,b,c=pool[i-1][0],pool[i][0],pool[i+1][0]
        assert (c-b)*(distance[i]-distance[i-1])>=(b-a)*(distance[i+1]-distance[i])
    return dict(eps=str(eps),n=len(rules),trace=trace,limits=[str(q) for q in w],signs=signs)
if __name__=="__main__":
    out=[proof(eps) for eps in (F(0),F(1,10**12))]
    for v in out:print(v["eps"],v["trace"])
    Path("symmetric.json").write_bytes((json.dumps(out,indent=1)+chr(10)).encode("ascii"))
