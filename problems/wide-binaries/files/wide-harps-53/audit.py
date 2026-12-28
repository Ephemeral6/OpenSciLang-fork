"""Joint diagnostics for the first HARPS binary and a conditional mixture check."""
from pathlib import Path
import sys
import numpy as np

from harps import overlap,write,sample
from posterior import original_draws,pooled,quantiles


def describe(d,tag):
    w=d["weight"]
    out=[]
    for k,v in d.items():
        if k in ("weight","sky_sign"):
            continue
        out.append([tag,k,*quantiles(v,None if tag=="archive" else w),np.average(v,weights=w)])
    return out


def events(d):
    P=d["P"]
    g=d["gamma_log"]
    z=d["Z"]
    return {"projected_le_07":P<=.7,"projected_gt_07":P>.7,
            "positive_depth":z>0,"positive_sky":d["sky_sign"]>0,
            "cosi_positive":d["cos_i"]>0,"ecc_below_06":d["e"]<.6,
            "inward":d["cos_delta"]<0,"r_gt_5s":P<.2,
            "gamma_le_0":g<=0,"gamma_ge_0314":g>=.314,"gamma_ge_0317":g>=.317,
            "v_resid_gt_25":d["chi2_v"]>25}


def distributions(z,tag):
    rows=[]
    w=z["weight"]
    for k,o in events(z).items():
        if np.sum(w[o])>0:
            med=quantiles(z["gamma_log"][o],w[o],(.5,))[0]
        else:
            med=""
        rows.append([tag,k,np.count_nonzero(o),len(w),np.average(o,weights=w),med])
    return rows


def match(post,arch):
    # Reweight the independent sample to match the archive's bin frequencies,
    # preserving the calculated within-bin distributions. Descriptive only.
    a=arch["gamma_log"]
    g=post["gamma_log"]
    w=post["weight"]
    ordered=np.argsort(g)
    sorted_a=np.sort(a)
    empirical=np.searchsorted(sorted_a,g[ordered],side="right")/len(a)
    def code(t,mode,n):
        size=len(t["P"])
        k=np.zeros(size,dtype=int)
        if "projection" in mode:
            k=np.minimum(n-1,(t["P"]*n).astype(int))
        if "depth" in mode:
            k=2*k+(t["Z"]>0)
        if "sky" in mode:
            k=2*k+(t["sky_sign"]>0)
        return k
    results=[]
    for mode in ("none","depth","sky","depth_sky","projection","projection_depth","projection_depth_sky"):
        for n in ([5,10,20,40] if "projection" in mode else [1]):
            raw=code(arch,mode,n)
            calc=code(post,mode,n)
            l=max(raw.max(),calc.max())+1
            target=np.bincount(raw,minlength=l)/len(raw)
            prior=np.bincount(calc,weights=w,minlength=l)/np.sum(w)
            assert np.all(prior[target>0]>0)
            ratio=target/np.maximum(prior,1e-250)
            adjusted=w*ratio[calc]
            eff=adjusted.sum()**2/(adjusted @ adjusted)
            summary=quantiles(g,adjusted)
            cdf=np.cumsum(adjusted[ordered])/adjusted.sum()
            gap=np.max(abs(cdf-empirical))
            results.append([mode,n,*summary,gap,eff,np.max(ratio)])
            if n in (1,20):
                print(mode,n,"median and grid CDF gap",summary[1],gap,eff,flush=True)
    return results


def literal(root,r,reference):
    # Evaluate the arctangent form on a spaced subsample, independently of
    # the normalized tangent formulation. As a negative control, shift only
    # the Gamma vector by one position, preserving its marginal distribution.
    values=[sample(root,53,k)[::17] for k in ("eccen","inc","phi0","delphi","logfM","Gam")]
    e,inc,om,f,m,g=values
    i,omega,nu=np.deg2rad([inc,om,f])
    angle=omega+nu
    q=np.cos(i)
    slopes=np.tan(angle)*q
    observed=r.sky[1]/r.sky[0]
    node=np.arctan((slopes-observed)/(1+slopes*observed))
    phi=np.arctan(-(np.cos(angle)+e*np.cos(omega))/(np.sin(angle)+e*np.sin(omega)))
    unit=-abs(np.cos(phi))*np.sign(np.sin(angle)+e*np.sin(omega))
    direction=unit[:,None]*np.column_stack((np.cos(node)+np.tan(phi)*q*np.sin(node),
                                           -np.sin(node)+np.tan(phi)*q*np.cos(node),
                                           -np.tan(phi)*np.sin(i)))
    p=np.sqrt(np.cos(angle)**2+q*q*np.sin(angle)**2)
    vf=2-(1-e*e)/(1+e*np.cos(nu))
    def test(scale):
        speed=r.vc*np.sqrt(10**(2*scale+m)*p*vf)
        return np.sum(((direction*speed[:,None]-r.y)/r.sigma)**2,axis=1)
    actual=test(g)
    control=test(np.roll(g,1))
    discrepancy=max(abs(actual-reference["chi2_v"][::17]))
    assert discrepancy<1e-5 and np.median(control)>10*np.median(actual)
    print("formula and shifted control",len(g),discrepancy,np.median(actual),np.median(control))
    return [[len(g),discrepancy,np.median(actual),np.median(control)]]


def run(root,dest):
    dest.mkdir(parents=True,exist_ok=True)
    r=overlap(root)[53][2]
    saved=original_draws(root,r)
    test=literal(root,r,saved)
    both,batches=pooled(r,full=True)
    print("public and independent P fractions",np.mean(saved["P"]<=.7),
          np.average(both["P"]<=.7,weights=both["weight"]))
    assert max(abs(batches[:,4]-.296))<.005
    stats=[]
    probs=[]
    hist=[]
    blocks=[]
    for tag,d in (("archive",saved),("both",both)):
        stats.extend(describe(d,tag))
        probs.extend(distributions(d,tag))
        for k,edges in [("gamma_log",np.linspace(-1,1,201)),("P",np.linspace(0.,1.,101)),
                        ("e",np.linspace(0.,1.,101)),("Z",np.linspace(-1.,1.,201))]:
            w=d["weight"]
            mass=np.histogram(d[k],bins=edges,weights=w)[0]/w.sum()
            assert abs(mass.sum()-1)<1e-10
            hist.extend([tag,k,a,b,p] for a,b,p in zip(edges[:-1],edges[1:],mass))
    for index,sel in enumerate(np.arange(len(saved["P"])).reshape(20,-1)):
        blocks.append([index,np.median(saved["gamma_log"][sel]),np.mean(saved["P"][sel]<=.7),
                       np.mean(saved["Z"][sel]>0),np.mean(saved["sky_sign"][sel]>0)])
    strata=match(both,saved)
    for tag,side in (("directed",1),("reverse",-1)):
        data,_=pooled(r,start=70,power=16,side=side,full=True)
        stats.extend(describe(data,tag))
        probs.extend(distributions(data,tag))
    write(dest/"profiles.csv","sample variable q16 median q84 mean",stats)
    write(dest/"events.csv","sample event raw_count raw_size weighted_fraction conditional_median",probs)
    write(dest/"bins.csv","sample variable left right mass",hist)
    write(dest/"mixtures.csv","strata bins q16 median q84 grid_cdf_gap weight_ess largest_ratio",strata)
    write(dest/"segments.csv","segment median P_le_07 Z_positive directed",blocks)
    write(dest/"residuals.csv","n max_abs_chi2_difference median_chi2 shifted_median_chi2",test)


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
