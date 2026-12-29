"""Exact planar geometry for the two free weights of three donor areas."""
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import combinations
from math import gcd


def add(u,v):
    return u[0]+v[0],u[1]+v[1]


def scale(c,v):
    return c*v[0],c*v[1]


def dot(u,v):
    return u[0]*v[0]+u[1]*v[1]


def det(u,v):
    return u[0]*v[1]-u[1]*v[0]


def average(v):
    return tuple(sum(x,F(0))/len(v) for x in zip(*v))


def apply(H,d):
    a,b,c=H
    x,y=d
    return a*x+b*y,b*x+c*y


def gain(H,v,d):
    return 2*dot(v,d)-dot(d,apply(H,d))


def weights(d):
    q=F(1,3)
    return q+d[0],q+d[1],q-sum(d)


def normal(w):
    return w[0]-F(1,3),w[1]-F(1,3)


def positive(H):
    a,b,c=H
    return a>0 and a*c>b*b


def optimum(H,v):
    if not positive(H):
        raise ValueError("need independent donor differences")
    a,b,c=H
    u,t=v
    z=a*c-b*b
    d=(F(c*u-b*t,z),F(a*t-b*u,z))
    if min(weights(d))>=0:
        return d
    # A concave quadratic on each edge of the simplex.
    corners=[normal(w) for w in [(1,0,0),(0,1,0),(0,0,1)]]
    choices=[]
    for p,q in combinations(corners,2):
        r=add(q,scale(-1,p))
        numerator=dot(r,add(v,scale(-1,apply(H,p))))
        step=F(numerator,dot(r,apply(H,r)))
        choices.append(add(p,scale(min(F(1),max(F(0),step)),r)))
    return max(choices,key=lambda x:gain(H,v,x))


def witness(v):
    # Three or fewer gradients suffice in the plane.
    best=None
    for i,x in enumerate(v):
        if x==(0,0):
            return {i:F(1)}
    for i,j in combinations(range(len(v)),2):
        x,y=v[i],v[j]
        if det(x,y)==0 and dot(x,y)<0:
            u=F(dot(y,y),dot(y,y)-dot(x,y))
            return {i:u,j:1-u}
    for i,j,k in combinations(range(len(v)),3):
        x,y,z=v[i],v[j],v[k]
        nums=det(y,z),det(z,x),det(x,y)
        if min(nums)>0 or max(nums)<0:
            t={ix:F(a,sum(nums)) for ix,a in zip((i,j,k),nums)}
            if best is None or min(t.values())>min(best.values()):
                best=t
    return best


def primitive(x,y):
    x,y=F(x),F(y)
    a,b=x.numerator*y.denominator,y.numerator*x.denominator
    k=gcd(a,b)
    return a//k,b//k


def compare(a,b):
    def half(r):
        x,y=r
        return int(y<0 or (y==0 and x<0))
    if half(a)!=half(b):
        return half(a)-half(b)
    d=det(a,b)
    return int(d<0)-int(d>0)


def rays(v):
    dirs={(1,0),(0,1),(-1,0),(0,-1)}
    for x,y in [*v,average(v)]:
        if x or y:
            t=primitive(y,-x)
            dirs.update([t,scale(-1,t)])
    return sorted(dirs,key=cmp_to_key(compare))


def best_count(H,v):
    if not positive(H):
        raise ValueError("singular donor field")
    mu=average(v)
    if mu==(0,0):
        return None
    directions=rays(v)
    trials=[]
    zeros=sum(x==(0,0) for x in v)
    for p,q in zip(directions,directions[1:]+directions[:1]):
        assert det(p,q)>0
        # Any strict positive combination lies in this open sector.
        r=add(scale(F(1,abs(p[0])+abs(p[1])),p),scale(F(1,abs(q[0])+abs(q[1])),q))
        proj=[dot(x,r) for x in v]
        assert sum(x==0 for x in proj)==zeros
        agg=dot(mu,r)
        assert agg
        if agg<=0:
            continue
        good=[m for m in proj if m>0]
        cost=dot(r,apply(H,r))
        cap=min(F(-1,3*w) for w in (*r,-sum(r)) if w<0)
        # Put every positive derivative strictly on the improving side.
        step=min(cap,F(min(good),cost),F(agg,cost))
        d=scale(step,r)
        assert min(weights(d))>=0 and gain(H,mu,d)>0
        assert sum(gain(H,x,d)>0 for x in v)==len(good)
        trials.append((len(good),gain(H,mu,d),d))
    assert len(trials)==len(directions)//2
    count,benefit,move=max(trials)
    return count,move,len(directions)


def checks():
    H=(F(1),F(0),F(1))
    for V,total in [([(1,1),(2,1),(4,-1)],3),
                    ([(1,0),(0,1),(-1,-2)],2),
                    ([(1,0),(-1,0),(2,1)],2),
                    ([(1,0),(0,0),(1,1)],2)]:
        out=best_count(H,V)
        assert out[0]==total
        cert=witness(V)
        assert (cert is None)==(total==len(V))
        if cert:
            assert sum(cert.values())==1
            assert all(sum(w*V[i][j] for i,w in cert.items())==0 for j in (0,1))
    assert best_count(H,[(-1,0),(1,0)]) is None
    assert weights(optimum(H,(10,0)))==(1,0,0)
    assert optimum(H,(F(1,20),F(1,20)))==(F(1,20),F(1,20))
    try:
        best_count((1,1,1),[(1,1)])
    except ValueError:
        pass
    else:
        raise AssertionError("singular case")


if __name__=="__main__":
    checks()
    print("all exact geometry controls passed")
