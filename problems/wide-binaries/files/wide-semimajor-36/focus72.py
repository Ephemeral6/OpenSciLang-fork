"""Additional check for the largest change under a hard upper cutoff.
Compare integrated masses and isolate a purely geometric exclusion.
"""
from pathlib import Path
import sys
import numpy as np
from scipy.stats import qmc
from scipy.special import ndtri,betainc
from scipy.optimize import brentq
from scipy.integrate import cumulative_simpson,quad
from scipy.interpolate import CubicSpline
from setup_data import load,write


def cdf(x):
    c=1-np.clip(x,0,2)
    s=np.sqrt((1+c)*(1-c))
    return (np.arctan2(s,c)-s*c+(2/3)*s**3)/np.pi


def moment_spline():
    # CDF-like integral of log10(F) times the reference beta density,
    # tabulated in theta to avoid endpoint singularities.
    th=np.linspace(0.,np.pi,65537)
    def f(s):
        return (2./np.pi*np.sin(s)**2*(1.+np.cos(s))*
                np.log10(np.maximum(1.e-250,2.*np.sin(.5*s)**2)))
    table=CubicSpline(th,cumulative_simpson(f(th),x=th,initial=0.))
    check=[]
    for y in (.001,.003,.05,.2,.7,1.,1.3,1.8,1.995,2.):
        a=np.arccos(1.-y)
        val,err=quad(f,0.,a,epsabs=2e-13,epsrel=2e-13)
        check.append([y,table(a).item(),val,abs(table(a)-val)])
        assert abs(table(a)-val)<1.e-11
    return lambda z:table(np.arccos(1.-z)),check


def check(view,k,power,moment):
    r,rho,f,cat=view
    seed=np.random.SeedSequence([245072,k]).generate_state(1)[0]
    u=qmc.Sobol(6,seed=int(seed),scramble=True).random_base2(power)
    u=u.clip(1e-14,1.-1e-14)
    T=1.+f*ndtri(u[:,0])
    t=T*rho
    v=(r.y+r.sigma*ndtri(u[:,1:4]))/r.vc
    v2=np.sum(v*v,axis=1)
    b=.021*ndtri(u[:,4])
    a=u[:,5]
    mask=a<.50
    z=np.empty_like(a)
    z[mask]=4*a[mask]-1.
    d=r.ell+r.width*ndtri((2*a[~mask]-1).clip(1e-14,1-1e-14))
    z[~mask]=d/np.hypot(t[~mask],d)
    p=np.sqrt(1.-z*z)
    l=t*z/p
    L=np.exp(-.5*((l-r.ell)/r.width)**2)
    prop=.5+L*t/(p**3*r.width*np.sqrt(2*np.pi))
    weight=L*(abs(b)<1)/(T*prop*v2**1.5)
    radius=r.s*t/p
    upper=cat*np.exp(2.5)
    assert np.all(radius/1.999>cat/np.e)
    geometric=radius>1.999*upper
    D=v2*t*10.**(-b)/p
    sky=p*(v[:,:2] @ r.sky)
    dep=z*v[:,2]
    cuts=[]
    for sign in (1,-1):
        cosine2=(dep+sky*sign)**2/v2
        s2=np.maximum(1.-cosine2,1e-20)
        wide=np.sqrt(np.maximum(0.,1-(1.-.999**2)/s2))
        hole=np.sqrt(np.maximum(0.,1-(1.-.001**2)/s2))
        cuts.extend([(np.maximum(left,D*.01),np.minimum(right,D*100.))
                     for left,right in ((1-wide,1-hole),(1+hole,1+wide))])
    masses=[]
    summary=[]
    means=[]
    integrals=[]
    for window in (False,True):
        intervals=[]
        B=np.zeros(len(p))
        logF=np.zeros(len(p))
        for lo,hi in cuts:
            if window:
                hi=np.minimum(hi,2.-radius/upper)
            good=hi>lo
            q=.5*weight[good]
            low=cdf(lo[good])
            B[good]+=q*(cdf(hi[good])-low)
            logF[good]+=q*(moment(hi[good])-moment(lo[good]))
            intervals.append((q,lo[good],hi[good],low,D[good]))
        def survival(g):
            a=10.**(-2*g)
            return sum(q @ (cdf(np.clip(a*d,lo,hi))-low)
                       for q,lo,hi,low,d in intervals)/B.sum()
        median=brentq(lambda g:survival(g)-.5,-.3,.55,xtol=1.e-10)
        summary.extend((B.sum()/len(p),median,survival(0.),B[geometric].sum()/B.sum()))
        masses.append(B)
        # Unnormalized conditional first moments include the common weights.
        integrals.append(.5*(B*np.log10(D)-logF))
        means.append([integrals[-1].sum()/B.sum(),.5*np.average(np.log10(v2),weights=B),
                      -.5*np.average(np.log10(p),weights=B),.5*np.average(np.log10(t),weights=B),
                      -.5*np.average(b,weights=B),-.5*logF.sum()/B.sum()])
        assert abs(means[-1][0]-sum(means[-1][1:]))<1.e-12
    a,bw=masses
    assert np.all(bw<=a+1.e-13) and not bw[geometric].any()
    mean0=np.divide(integrals[0],a,where=a>0,out=np.zeros_like(a))
    via=np.average(mean0,weights=bw)
    within=means[1][0]-via
    between=via-means[0][0]
    delta=np.subtract(means[1],means[0])
    assert within>0 and abs(within+between-delta[0])<1.e-12
    effects=[r.i,k,means[0][0],means[1][0],within,between,*delta]
    loss=a-bw
    cut=(0,3,10,20,30,100000000)
    table=[]
    for lo,hi in zip(cut[:-1],cut[1:]):
        select=(abs(l)>=lo)&(abs(l)<hi)
        table.append([r.i,k,lo,hi,a[select].sum()/a.sum(),bw[select].sum()/bw.sum(),
                      loss[select].sum()/a.sum()])
    np.testing.assert_allclose(np.sum([v[4:] for v in table],axis=0),[1.,1.,1.-bw.sum()/a.sum()])
    return [r.i,k,*summary,1.-bw.sum()/a.sum(),a[geometric].sum()/loss.sum()],table,effects


def main(root,out):
    x=np.linspace(0.,2.,10001)
    assert np.max(abs(cdf(x)-betainc(1.5,2.5,x/2)))<1.e-13
    out.mkdir(parents=True,exist_ok=True)
    views=load(root)[0]
    table=[]
    strata=[]
    effects=[]
    moment,tests=moment_spline()
    write(out/"moment.csv","F spline quad absolute_error",tests)
    for i in (72,3,59):
        for k in range(8):
            q,s,d=check(views[i-1],k,17,moment)
            if i==72:
                table.append(q)
                strata.extend(s)
            effects.append(d)
        print(i,"means and components",np.round(np.mean(effects[-8:],axis=0),7),flush=True)
    write(out/"components.csv","id batch mean mean_cut within between total velocity "
          "projection scale mass factor",effects)
    write(out/"pair72.csv","id batch norm median p_ge_0 forced_mass norm_cut median_cut "
          "p_ge_0_cut forced_after lost forced_share_loss",table)
    write(out/"depth72.csv","id batch abs_depth_lo abs_depth_hi fraction fraction_cut removed",strata)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
