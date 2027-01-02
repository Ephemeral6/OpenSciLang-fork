"""Independent check of Fig. 5 of doi:10.1038/ncomms5164. Python 3.12.
Use without arguments for the assignment calculation, or pass page 6
rendered at 720 dpi by pdftoppm (upper 4100 rows suffice) for both.
No redistribution of the figure. Pixel boxes are for the publisher PDF.
"""
import sys
from collections import Counter
from math import atan2, degrees
from itertools import product

centres = [(134,137,155,173,214,236,268), (124,158,163,175,175,189,232),
           (158,163,175,189,232), (12,296,313,323,351)]


def measure(path):
    from PIL import Image
    import numpy as np
    img = np.asarray(Image.open(path))
    for x0,y0,r1,r2 in [(2460,1150,331,332),(4460,1140,333,325),
                        (2460,2385,345,343),(4460,2390,330,336)]:
        crop = img[y0-390:y0+390,x0-390:x0+390,:3]
        y,x = np.indices(crop.shape[:2])-390
        ann = np.abs(np.hypot(x/r1,y/r2)-1)<.09
        dark = ann & (crop.max(axis=2)<25)
        X,Y = x[dark],y[dark]
        mask = np.ones(len(X),bool)
        # Fit an axis-aligned ellipse, trimming strokes unrelated to the rim.
        H = np.stack([X*X,Y*Y,X,Y],axis=1)
        for threshold in [7,5,4,4,4,4]:
            a,b,c,d = np.linalg.lstsq(H[mask],np.ones(mask.sum()),rcond=None)[0]
            u,v = -c/(2*a),-d/(2*b)
            rx,ry = np.sqrt((1+a*u*u+b*v*v)/np.array([a,b]))
            mask = abs(np.hypot((X-u)/rx,(Y-v)/ry)-1)*rx<threshold
        dots = ann & (crop.max(axis=2)-crop.min(axis=2)>40)
        points = set(zip(*[s.tolist() for s in np.where(dots)]))
        angles = []
        while points:
            group = [points.pop()]
            for i,j in group:
                for neighbor in [(i-1,j),(i+1,j),(i,j+1),(i,j-1)]:
                    if neighbor in points:
                        points.remove(neighbor)
                        group.append(neighbor)
            ys,xs = zip(*group)
            if not (20<=max(xs)-min(xs)+1<=24 and 18<=max(ys)-min(ys)+1<=24):
                continue
            east = ((min(xs)+max(xs))/2-390-u)/rx
            north = (390+v-(min(ys)+max(ys))/2)/ry
            if .97 < np.hypot(east,north) < 1.09:
                angles.append(degrees(atan2(east,north))%360)
        print('ellipse',x0+u,y0+v,rx,ry,'angles',sorted(angles))
        yield tuple(sorted(round(k)%360 for k in angles))


def arc(x,y):
    step = (x-y)%360
    return min(step,360-step)


def gain(a,b,c,e):
    # Freeze the actual middle angle. Changes of slope for the nearest
    # point on C's arc and the farthest on A's occur only at these turns.
    knots = {b-e,b+e}
    for t in (a,c,c-e,c+e,a+180-e,a+180+e,a+180,c+180):
        knots.update(t+360*k for k in (-1,0,1) if b-e<=t+360*k<=b+e)
    return min(max(0,arc(c,m)-e)-min(180,arc(a,m)+e) for m in knots)


def distribution(A,B,C,e):
    # Count disjoint assignments by the sets already used and both scores.
    states = Counter({(0,0,0,0):1})
    for b in B:
        costs = {(1<<i,1<<j):gain(a,b,c,e)
                 for i,a in enumerate(A) for j,c in enumerate(C)}
        new = Counter()
        for (ma,mc,n,k),count in states.items():
            for (ia,ic),g in costs.items():
                if not (ma&ia or mc&ic):
                    new[ma|ia,mc|ic,n+(g>0),k+(g>30)] += count
        states = new
    out = Counter()
    for (_,_,n,k),count in states.items():
        out[n,k] += count
    return out


if __name__=='__main__':
    A,R,B,C = centres if len(sys.argv)==1 else list(measure(sys.argv[1]))
    assert [A,R,B,C]==centres and not (Counter(B)-Counter(R))
    assert arc(359,1)==2 and arc(0,180)==180
    assert gain(0,0,90,5)==70 and gain(90,0,0,5)==-100
    for pool in (A,A[:-1]):
        print('central lower limits', [min(gain(a,b,c,0) for a,c in product(pool,C)) for b in B])
    for e in (5,6):
        dist = distribution(A,B,C,e)
        print('radius',e,sorted(dist.items()),'total',sum(dist.values()))
        for i in (0,1):
            m = min(key[i] for key in dist)
            print('minimum',m,'attained in',sum(n for key,n in dist.items() if key[i]==m))
