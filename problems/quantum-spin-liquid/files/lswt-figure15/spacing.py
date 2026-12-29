"""Convergence of plotted secant intersections versus momentum quadrature."""
import math
import sys
from pathlib import Path
import numpy as np

from model import ROOT, ctx, reference, midpoint, save


def intersection(x,a,y,b):
    assert x<y and a*b<=0 and a!=b
    return x-(y-x)*a/(b-a)


def col_at_half(n):
    """Explicit midpoint sum of the limiting csc integrand at g=1/2."""
    q=2-math.fsum(1/math.sin(math.pi*(j+.5)/n) for j in range(n))/n
    assert abs(midpoint(n,1,.5)-q)<2.e-12
    return q


def plot_grid(side,den,n):
    # Use rationally specified coupling steps 1/den starting at one half.
    if n=="limit":
        value=lambda x: 2*reference(side,x)
    else:
        value=lambda x: midpoint(n,n,x)
    direction=1 if side=="C" else -1
    step=lambda k: .5+direction*(k/den)
    j=1
    while value(step(j))<0:
        j+=1
        assert j<den/2
    x,y=sorted((step(j-1),step(j)))
    if n=="limit" and x==.5:
        return x,y,None,value(y),y
    a,b=value(x),value(y)
    return x,y,a,b,intersection(x,a,y,b)


def run(out):
    ctx.prec=160
    results=[]
    for side in ("N","C"):
        root=sum(ROOT[side])/2
        for den in (20,40,80,160,320,640):
            for n in (50,100,200,400,800,"limit"):
                x,y,a,b,r=plot_grid(side,den,n)
                results.append(dict(side=side,step=1/den,n=n,left=x,right=y,
                                    left_m0=a if a is not None else "negative divergent",
                                    right_m0=b,crossing=r,error=r-root))
                if den==20 or n=="limit":
                    print(side,den,n,f"{r:.9f}",f"{r-root:+.7g}")
    save(out,"spacing",results)
    axis=[]
    for n in (25,50,100,200,400,800,1600,3200,6400,12800,25600):
        z=col_at_half(n)
        axis.append(dict(n=n,height=z,after_log=z+(2/math.pi)*math.log(n)))
    save(out,"endpoint",axis)
    # Negative control against interpreting the continuous curve as a finite line segment.
    assert results[41]["n"]=="limit" and results[41]["crossing"]==.55
    assert axis[-1]["height"] < axis[0]["height"]


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(Path(sys.argv[1]))
