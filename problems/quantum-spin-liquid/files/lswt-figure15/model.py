"""Test ordinate conventions and example mesh/line biases in Schulz et al."""
import csv
import math
from pathlib import Path
import sys
from functools import lru_cache

import numpy as np
from flint import ctx,arb

sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"lswt-half-expansion"))
from quadrature import integral,save


# The PDF content stream uses coordinates before an overall 0.1 scale.
WIDTH = 4.48446
GW,MW = WIDTH*3/(4793.08-1987.09),WIDTH/(4227.93-2075.39)
ROOT = {"N":(.3779232136,.3779232138),"C":(.5127051441,.5127051443)}
ORDER = {"N":np.arange(-20,9)/20,"C":np.arange(10,41)/20}


def load(path):
    with (path/"vertices.csv").open(encoding="utf8") as f:
        rows=list(csv.DictReader(f))
    for row in rows:
        for key in ("g","height","grid"):
            row[key]=float(row[key])
        for key in ("stroke","part","interior","fit"):
            row[key]=int(row[key])
    return rows


@lru_cache(None)
def reference(side,g):
    # The bound from the earlier record remains valid up to e=1.
    e=abs(arb("0.5")-arb(str(g)))
    assert e>0 and e<1
    d=integral(side,e,4,56)[0]
    v=arb("0.5")-d
    assert v.rad()<arb("1e-11")
    return float(v)


@lru_cache(None)
def midpoint(nx,ny,g):
    x=np.cos(np.pi*(np.arange(nx)+.5)/nx)[:,None]
    y=np.cos(np.pi*(np.arange(ny)+.5)/ny)[None,:]
    if g<0.5:
        A,B=1-g*(1-x*y),(x+y)/2
    elif g>0.5:
        A,B=2*g+y,x*(1+2*g*y)
    else:
        # Collinear limiting ratio at the nonzero discrete wave vectors.
        return 2-float(np.mean(1/np.sin(np.pi*(np.arange(nx)+.5)/nx)))
    d=(A-B)*(A+B)
    assert np.min(d)>0
    return 2-float(np.mean(A/np.sqrt(d)))


def rms(d):
    return float(np.sqrt(np.mean(np.square(d))))


def anchors(allrows,out):
    records=[]
    summary=[]
    for side in ("N","C"):
        use=[r for r in allrows if r["side"]==side and r["fit"]]
        assert len(use)==(4 if side=="N" else 3)
        for r in use:
            x=r["g"]
            g=r["grid"]
            y=r["height"]
            m=reference(side,g)
            # Test both fixed conventions even allowing a full line width
            # along BOTH axes, in addition to the apparent vector coordinates.
            mi,ma=sorted(reference(side,x+offset) for offset in (-GW,GW))
            dist_1=max(0,mi-y-MW,y-MW-ma)
            dist_2=max(0,2*mi-y-MW,y-MW-2*ma)
            assert dist_1>0
            records.append(dict(side=side,id0=r["stroke"],g=g,ordinate=y,
                                spin_half=m,twice=2*m,mesh100=midpoint(100,100,g),
                                dist_m=dist_1,dist_twice=dist_2,
                                err_m=y-m,err_twice=y-2*m,
                                err_mesh100=y-midpoint(100,100,g)))
        a=[p for p in records if p["side"]==side]
        for key in ("m","twice","mesh100"):
            diffs=[r["err_"+key] for r in a]
            summary.append(dict(side=side,model=key,n=len(diffs),rms=rms(diffs),
                                max_abs=max(map(abs,diffs)),mean=np.mean(diffs)))
    save(out,"vertices_sample",records)
    save(out,"ordinate_tests",summary)


def scan(vertices,out):
    records=[]
    for side in ("N","C"):
        same=[v for v in vertices if v["side"]==side]
        use=[v for v in same if v["fit"]]
        other=[v for v in same if v["interior"] and not v["fit"]]
        for n in range(8,257):
            def errors(rows):
                return [v["height"]-midpoint(n,n,v["grid"]) for v in rows]
            a,b=errors(use),errors(other)
            records.append(dict(side=side,n=n,selected=len(a),other=len(b),
                                rms_selected=rms(a),max_selected=max(map(abs,a)),
                                rms_other=rms(b),max_other=max(map(abs,b))))
        opts=[r for r in records if r["side"]==side]
        print("best",min(opts,key=lambda r:r["rms_selected"]))
        print("at100",opts[100-8])
    save(out,"mesh_scan",records)


def segment_shift(side,axis,values):
    # Never bridge the two different reference states.
    left,right = ((.35,.40) if side=="N" else (.50,.55))
    a,b=(float(np.interp(x,axis,values)) for x in (left,right))
    assert a*b < 0
    return left-(right-left)*a/(b-a),a,b


def sequence(vertices,out):
    data=[]
    endpoints=[]
    for side in ("N","C"):
        V=[r for r in vertices if r["side"]==side]
        assert len([r for r in V if r["height"]==0])==1
        anchor=next(r["g"] for r in V if r["height"]==0)
        root=sum(ROOT[side])/2
        obs=2*reference(side,anchor)
        # Check what the tip alone implies about matching the continuum.
        lowest=min(2*reference(side,anchor+offset) for offset in (-GW,GW))
        print("axis",side,anchor,anchor-root,obs,lowest)
        endpoints.append(dict(side=side,axis_intercept=anchor,
                              continuum_lo=ROOT[side][0],continuum_hi=ROOT[side][1],
                              shift=anchor-root,linewidths=abs(anchor-root)/GW,
                              twice_at_tip=obs,minimum_twice_full_width=lowest))
        for nx,ny in [(50,50),(50,100),(100,50),(100,100),(200,200),(400,400)]:
            axis=ORDER[side]
            values=[midpoint(nx,ny,float(g)) for g in axis]
            estimated,u,v=segment_shift(side,axis,values)
            # Full short-dash path, not just selected vertices. Integer
            # multiples of 0.05 are only an exploratory interpolation model.
            dist=[];window=[];pen=[]
            for r in V:
                x,y=r["g"],r["height"]
                diff=y-np.interp(x,axis,values)
                dist.append(diff)
                if (side=="N" and x<.3001) or (side=="C" and x>.6999):
                    window.append(diff)
                low,high=sorted(np.interp([x-GW,x+GW],axis,values))
                pen.append(max(0,low-y-MW,y-MW-high))
            data.append(dict(side=side,nx=nx,ny=ny,ordinate_left=u,ordinate_right=v,
                             model_cross=estimated,model_minus_tip=estimated-anchor,
                             n_path=len(V),all_rms=rms(dist),all_max=max(map(abs,dist)),
                             n_stable=len(window),stable_rms=rms(window),
                             stable_max=max(map(abs,window)),fail_full_width=sum(p>0 for p in pen),
                             gap_full_width=max(pen)))
    save(out,"intercepts",endpoints)
    save(out,"segments",data)


def run(private,out):
    ctx.prec=160
    out.mkdir(exist_ok=True,parents=True)
    vertices=load(private)
    anchors(vertices,out)
    sequence(vertices,out)
    scan(vertices,out)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(*map(Path,sys.argv[1:3]))
