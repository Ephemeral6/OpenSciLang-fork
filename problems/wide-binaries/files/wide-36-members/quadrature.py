"""One-dimensional conditional normal integrals and exact convolution of count laws."""
from pathlib import Path
from math import sqrt,pi,exp
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

from member_data import ARCH,OTHER,catalog,ordered,rows,write
from measure import groups,score


def prob(p,ep,r,er,h):
    def integrand(t):
        z=1/h-(p+ep*t)**2
        if z<=0:
            outside=1.
        else:
            root=sqrt(z)
            outside=ndtr((-root-r)/er)+ndtr((r-root)/er)
        return outside*exp(-t*t/2)/sqrt(2*pi)
    limit=sqrt(1/h)
    pts=[0.]
    pts.extend(z for z in ((limit-p)/ep,(-limit-p)/ep) if abs(z)<12.)
    # Break at rapid transitions of either tail as well as the endpoints.
    for m in (-6,-3,0,3,6):
        z=1/h-(r+m*er)**2
        if z>0:
            pts.extend(t for t in ((sqrt(z)-p)/ep,(-sqrt(z)-p)/ep) if abs(t)<12.)
    s,err=quad(integrand,-12,12,points=sorted(set(pts)),
               epsabs=1e-12,epsrel=1e-12,limit=300)
    assert err<1e-10 and -1e-12<=s<=1+1e-12
    return min(1.,max(0.,s))


def law(a):
    v=np.array([1.])
    for y in a:
        v=np.convolve(v,[1-y,y])
    assert abs(v.sum()-1)<1e-12 and np.min(v)>=0
    assert abs(v @ np.arange(len(v))-sum(a))<1e-11
    return v


def controls():
    for t in [.2,.5,1.,2.,6.]:
        assert abs(prob(0.,1.,0.,1.,1/(t*t))-exp(-t*t/2))<1e-10
    assert np.array_equal(law([1.,0.,1.]),[0.,0.,1.,0.])
    assert np.allclose(law([.5,.25]),[.375,.5,.125])


def main(root,dest):
    controls()
    result=[]
    output=[]
    bounds=[]
    for tag,name in [("corrected",ARCH),("other",OTHER)]:
        base=catalog(root,name)
        g=groups(ordered(dest/"membership.csv",base))
        cells={i:score(t) for i,t in enumerate(base.values(),1)}
        cross={int(r["id"]):float(r["fraction_above"]) for r in rows(dest/"crossings.csv")
               if r["mode"]=="component" and r["input"]==tag}
        assert set(cross)==set(g["union40"])
        probs={}
        for i,c in cells.items():
            p,ep,r,er,_,_,h=c["data"]
            u=prob(p,ep,r,er,h)
            v=prob(r,er,p,ep,h)
            assert abs(u-v)<1e-10
            probs[i]=u
            output.append([tag,i,u,v,abs(u-v),cross.get(i,"")])
        print(tag,"max order discrepancy",max(z[4] for z in output if z[0]==tag),
              "simulation difference",max(abs(probs[i]-cross[i]) for i in cross))
        def sample(ids):
            return law([probs[i] for i in sorted(ids)])
        comparisons=[("st","v5"),("st","v2"),("v2","v5")]
        for a,b in comparisons:
            x=set(g[a])-set(g[b])
            y=set(g[b])-set(g[a])
            assert len(x)==len(y) and len(g[a])==len(g[b])==36
            scale=lambda ids,k:sum(cells[i][k] for i in ids)/36
            low=scale(x,"lo")-scale(y,"hi")
            high=scale(x,"hi")-scale(y,"lo")
            mid=scale(x,"x")-scale(y,"x")
            assert low<=mid<=high
            sky=scale(x,"p2")-scale(y,"p2")
            radial=scale(x,"r2")-scale(y,"r2")
            assert sky+radial==mid
            lab=a+"-"+b
            bounds.append([tag,lab,*map(float,[low,mid,high,sky,radial])])
            # Common objects have exactly the same errors on both sides.
            q=np.convolve(sample(x),sample(y)[::-1])
            j=len(y)
            print(lab,"negative, zero, positive, exactly two",q[:j].sum(),q[j],
                  q[j+1:].sum(),q[j+2] if j>=2 else 0.)
            result.extend([tag,lab,k-j,t] for k,t in enumerate(q))
        for a in ["all75","st","v2","v5","common32"]:
            result.extend([tag,a,k,t] for k,t in enumerate(sample(g[a])))
    write(dest/"order.csv","input id first second abs_difference simulation",output)
    write(dest/"counts.csv","input selection value probability",result)
    write(dest/"effects.csv","input comparison rounding_lo delta_q rounding_hi delta_sky delta_radial",bounds)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
