"""Check the largest median discrepancy of the direct sampler, outside both lists."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc
from scipy.optimize import brentq
from setup_data import load,write
from focus72 import cdf


def run(view,k):
    r,ratio,err,cat=view
    assert r.i==2
    seed=np.random.SeedSequence([240502,k]).generate_state(1)[0]
    u=qmc.Sobol(7,scramble=True,seed=int(seed)).random_base2(18)
    u=u.clip(1e-14,1.-1.e-14)
    means=np.vstack([r.y,np.zeros((3,3))])
    sigma=np.array([r.sigma,*(np.minimum(r.sigma,m) for m in (30.,10.,3.))])
    probs=np.array([.4,.2,.2,.2])
    j=np.searchsorted(probs.cumsum(),u[:,0])
    v=means[j]+sigma[j]*ndtri(u[:,1:4])
    logpdf=np.stack([-.5*(((v-m)/s)**2).sum(axis=1)-np.sum(np.log(s))
                     for m,s in zip(means,sigma)])
    correction=probs @ np.exp(logpdf-logpdf[0])
    z=u[:,4]*2.-1.
    p=np.sqrt(1.-z*z)
    T=1.+err*ndtri(u[:,5])
    b=.021*ndtri(u[:,6])
    t=T*ratio
    S=np.sum(v*v,axis=1)/r.vc**2
    D=S*t*10.**(-b)/p
    w=S**(-1.5)*np.exp(-.5*((t*z/p-r.ell)/r.width)**2)*(abs(b)<1.)/T
    upper=2.-t*r.s/(p*cat*np.exp(2.5))
    assert np.all(t*r.s/(p*1.999)>cat/np.e)
    bounds=[]
    for sign in (1.,-1.):
        vec=np.column_stack([p*r.sky[0]*sign,p*r.sky[1]*sign,z])
        s2=np.maximum(1.e-15,np.sum(np.cross(vec,v)**2,axis=1)/(S*r.vc**2))
        a=np.sqrt(np.maximum(0.,1-(1.-.999**2)/s2))
        q=np.sqrt(np.maximum(0.,1-(1.-.001**2)/s2))
        bounds.extend(((1.-a,1.-q),(1.+q,1.+a)))
    output=[]
    for cut in (0,1):
        parts=[]
        for lo,hi in bounds:
            x=np.maximum(D/100.,lo)
            y=np.minimum(D*100.,hi)
            if cut:
                y=np.minimum(y,upper)
            ok=y>x
            parts.append((x[ok],y[ok],cdf(x[ok]),D[ok],w[ok],correction[ok]))
        def probability(g):
            t=10.**(-2*g)
            sums=np.zeros(2)
            for x,y,a,d,b,c in parts:
                weight=b*(cdf(np.clip(d*t,x,y))-a)
                sums+=[np.sum(weight/c),np.sum(weight)]
            return sums
        total=probability(-1.)
        med=[brentq(lambda g:probability(g)[j]/total[j]-.5,-1.,1.,xtol=1e-9)
             for j in (0,1)]
        output.extend(med)
    return [2,k,*output]


def main(root,out):
    view=load(root)[0][1]
    out.mkdir(parents=True,exist_ok=True)
    results=[]
    for k in range(8):
        results.append(run(view,k))
        print(results[-1],flush=True)
    assert max(t[2] for t in results)-min(t[2] for t in results)<.01
    assert min(abs(t[3]-t[2]) for t in results)>.05
    write(out/"slow.csv","id batch free uncorrected bounded uncorrected_bounded",results)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
