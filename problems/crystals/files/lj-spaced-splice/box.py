"""Cross-check coarser radial intervals and four-edge distances using Cartesian boxes."""
from fractions import Fraction as Q
from math import ceil, isqrt
from itertools import product
from pathlib import Path
import argparse
import json

import numpy as np

U = 10**9


def divide(pieces, degree):
    # Each piece has constant density with respect to r^degree.
    high = []
    m = Q(0)
    for lo,hi,den in pieces:
        prev = m
        m += den * (hi**degree - lo**degree)
        high.append((prev,m,lo**degree,den))
    n = ceil(m)
    # Search near a floating proposal, followed by a full integer enclosure test.
    borders = []
    for j in range(n+1):
        f = m*j/n
        prev,total,base,den = next(v for v in high if v[1]>=f)
        assert prev <= f <= total
        x = (base + (f-prev)/den)*U**degree
        l = int(float(x)**(1/degree))
        a,b = x.numerator,x.denominator
        while l**degree*b>a:
            l-=1
        while (l+1)**degree*b<=a:
            l+=1
        assert l**degree*b<=a<(l+1)**degree*b
        borders.append(l)
    return list(zip(borders[:-1],(k+1 for k in borders[1:])))


def divide_outer(lo, hi, mass, power):
    # One whole ramp or one block of constant volume density.
    n = ceil(mass)
    x = lo**power * U**power
    y = hi**power * U**power
    first,last,b = x.numerator*y.denominator, y.numerator*x.denominator, x.denominator*y.denominator*n
    roots = []
    for i in range(n+1):
        v = (n-i)*first + i*last
        t = round((v/b)**(1/power))
        if b*t**power>v:
            t-=1
        assert b*t**power<=v<b*(t+1)**power
        roots.append(t)
    return list(zip(roots[:-1],(r+1 for r in roots[1:])))


def rebuild(root, width):
    d = root/"problems/crystals/files/20261227-031208-gavinnull-13c8/cert-R36.json"
    obj = json.loads(d.read_text(encoding="utf-8"))
    z = Q(obj["lam"])*10**12/(10**12-29999)
    c = Q(999956829463,10**12)
    h = c/50
    assert z*sum(map(Q,obj["weights"])) <= 14
    p,q = map(Q,obj["radii"])
    pairs = [(int(U*c*p),ceil(U*c*q))]*14
    bands = []
    for x,v in zip(obj["ramp_ends"],obj["ramp_coef"]):
        hi = c*Q(x)
        lo = hi-h
        density = z*Q(v)*50/(c*c)
        if hi<=5:
            if not bands or len(bands[-1]) == width or bands[-1][-1][1]!=lo:
                bands.append([])
            bands[-1].append((lo,hi,density))
        else:
            pairs.extend(divide_outer(lo,hi,density*(hi+lo)*h,2))
    for band in bands:
        pairs.extend(divide(band,2))
    g = Q(227363409,223169105)
    y = z*Q(obj["D"])/(3*c**3)
    for i in range(3599,4600,2):
        lo,hi = Q(i,100),Q(i+2,100)
        need = y*(hi**3-lo**3)*(g if i+2>3610 else 1)
        pairs.extend(divide_outer(lo,hi,need,3))
    return sorted(pairs)


def four(a, b, c, d, p, q):
    n, m = None,None
    for x,l,h in [(a,c,d),(b,c,d),(c,a,b),(d,a,b)]:
        if p*x < q*l or p*x > q*h:
            y = l if p*x<q*l else h
            t, r = (x*x+y*y)*q-2*p*x*y, q
        else:
            t,r = x*x*(q*q-p*p),q*q
        if n is None or n*r>t*m:
            n,m=t,r
    return n,m


def verify(pairs,path,a):
    with np.load(path,allow_pickle=False) as z:
        xx,yy,pp=z["X"],z["Y"],z["pole"]
    assert len(pairs)==len(xx)==len(yy)==len(pp)
    grid={}
    dirs=list(product((-1,0,1),repeat=3))
    stop=int(U*a)+50000
    assert int(U*a)==U*a
    step=stop+max(v-u for u,v in pairs)+2
    print("n and box index step",len(pairs),step)
    T2=stop*stop
    adj=close=0
    least,div,worst=T2,1,None
    def cover(lo,hi,x,den):
        r,t=(lo*x,hi*x) if x>=0 else (hi*x,lo*x)
        s,e=r//den,-((-t)//den)
        assert e-s <= step-stop
        return s,e
    for i,(l,h) in enumerate(pairs):
        x,y,t=int(xx[i]),int(yy[i]),int(pp[i])
        den=2**48+x*x+y*y
        r,s,u=x<<25,y<<25,(2**49-den)*t
        assert den**2==r*r+s*s+u*u
        A,B=cover(l,h,r,den)
        C,D=cover(l,h,s,den)
        E,F=cover(l,h,u,den)
        j,k,n=A//step,C//step,E//step
        for di,dj,dk in dirs:
            row=grid.get((j+di,k+dj,n+dk))
            if row is None:
                continue
            adj+=len(row)
            for o,p,q,m,b,c,z,v,w,g,f,hh,ii in row:
                dx=max(0,A-p,o-B)
                dy=max(0,C-m,q-D)
                dz=max(0,E-c,b-F)
                if dx*dx+dy*dy+dz*dz>=T2:
                    continue
                close+=1
                num,dd=four(l,h,f,hh,r*z+s*v+u*w,den*g)
                if num*div<least*dd:
                    least,div,worst=num,dd,(ii,i)
        grid.setdefault((j,k,n),[]).append((A,B,C,D,E,F,r,s,u,den,l,h,i))
    print("box neighbours, four-edge checks",adj,close)
    print("argmin, lower distance in 1e-12", worst,isqrt(least*10**6//div))
    assert least>=(U*a)**2*div
    print("VALID")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",type=Path,default=Path("."))
    ap.add_argument("--file",type=Path,default=Path(__file__).with_name("directions.npz"))
    ap.add_argument("--width",type=int,default=6)
    ap.add_argument("--a",type=Q,default=Q(".86"))
    args=ap.parse_args()
    verify(rebuild(args.root,args.width),args.file,args.a)
