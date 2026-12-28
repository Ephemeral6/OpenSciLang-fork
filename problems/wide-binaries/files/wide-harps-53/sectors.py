"""Which inclination sectors differ, and what do they imply for Gamma?
Sector definitions were motivated by inspecting the discrepancy.
"""
from pathlib import Path
import sys
import numpy as np
from harps import overlap,sample,write
from posterior import pooled,original_draws,quantiles


def sectors(d):
    inc=d["inclination"]
    return {"all":np.ones(len(inc),dtype=bool),
            "pos_acute":(inc>0)&(inc<90),"pos_obtuse":inc>90,
            "neg_acute":(inc<0)&(inc>-90),"neg_obtuse":inc<-90}


def separate(d,tag):
    w=d["weight"]
    result=[]
    g=d["gamma_log"]
    fields=["P","Z","e","phase","inclination","speed","chi2_v"]
    for key,mask in sectors(d).items():
        fraction=np.average(mask,weights=w)
        if not fraction:
            result.append([tag,key,0,0,0]+[""]*(3+len(fields)))
            continue
        y=w[mask]
        med=[quantiles(d[k][mask],y,(.5,))[0] for k in fields]
        rec=[tag,key,mask.sum(),fraction,np.average(d["P"][mask]<=.7,weights=y),
             *quantiles(g[mask],y),*med]
        result.append(rec)
        print(tag,key,*np.round(rec[3:],6),flush=True)
    return result


def table(d,name,r):
    terms=[np.log10(d["speed"]/r.vc),-.5*np.log10(d["F"]),
           -.5*d["mass_log"],-.5*np.log10(d["P"])]
    np.testing.assert_allclose(sum(terms),d["gamma_log"],atol=1e-12,rtol=0)
    w=d["weight"]
    return [name,np.average(d["gamma_log"],weights=w),*[np.average(y,weights=w) for y in terms]]


def conditional_tests(saved,draws):
    results=[]
    for name in ("gamma_log","P","e","Z","phase","speed","chi2_v"):
        for sector in ("all","pos_acute","pos_obtuse"):
            u=np.sort(saved[name][sectors(saved)[sector]])
            sel=sectors(draws)[sector]
            v=draws[name][sel]
            y=draws["weight"][sel]
            k=np.argsort(v)
            a=v[k]
            b=y[k]
            # Compute both sides of the merged steps. In case of ties in
            # the saved sample compare to its full pre/post jump values.
            left=np.searchsorted(u,a,side="left")/len(u)
            right=np.searchsorted(u,a,side="right")/len(u)
            cw=np.cumsum(b)/b.sum()
            distance=max(np.max(abs(left-(cw-b/b.sum()))),np.max(abs(right-cw)))
            # Distinct knots in the archive, accounting for repeated draws.
            p=np.r_[0.,cw]
            t=np.arange(1,len(u)+1)/len(u)
            max_up=np.max(t-p[np.searchsorted(a,u,side="right")])
            max_down=np.max(p[np.searchsorted(a,u,side="left")]-(t-1/len(u)))
            gap=max(distance,max_up,max_down)
            results.append([name,sector,len(u),len(v),gap])
    return results


def check_sign(r):
    # A radius-near value of h_y vanishes at this signed depth:
    # h_y = Z v_x - P u_x v_z. h_z is strictly positive for +u here.
    threshold=r.sky[0]*r.y[2]/r.y[0]
    assert r.sky[0]*r.y[1]-r.sky[1]*r.y[0]>0 and threshold>0
    results=[]
    for sign in (1,-1):
        for off in (-.001,.001):
            l=sign*threshold+off
            h=np.cross(np.r_[sign*r.sky,l],r.y)
            assert np.sign(h[1])==np.sign(off) and np.sign(h[2])==sign
            results.append([sign,l,off,*h])
    return results


def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    r=overlap(root)[53][2]
    saved=original_draws(root,r)
    data,bat=pooled(r,full=True)
    assert np.all(saved["inclination"]>0)
    # Use a second set of randomized nets and a different proposal.
    mixture,_=pooled(r,20,17,8,"mixture",full=True)
    parts=[]
    accounting=[]
    hist=[]
    batches=[]
    grid=np.linspace(-1,1,201)
    for tag,d in [("archive",saved),("model",data),("mixture",mixture)]:
        parts.extend(separate(d,tag))
        accounting.append(table(d,tag,r))
        indices=sectors(d)
        g=d["gamma_log"]
        w=d["weight"]
        for key,a in indices.items():
            if not a.any():
                continue
            m=np.histogram(g[a],bins=grid,weights=w[a])[0]/w[a].sum()
            hist.extend([tag,key,x,y,u] for x,y,u in zip(grid[:-1],grid[1:],m))
        for k in range(20 if tag=="archive" else 8):
            step=len(g)//(20 if tag=="archive" else 8)
            sl=slice(k*step,(k+1)*step)
            a=indices["pos_acute"][sl]
            batches.append([tag,k,np.average(a,weights=w[sl]),
                            *quantiles(g[sl][a],w[sl][a]),np.average(d["P"][sl]<=.7,weights=w[sl])])
    write(out/"sectors.csv","sample sector raw_count fraction P_le_07 q16 median q84 "
          "P_med Z_med e_med phase_med inclination_med speed_med chi2_v_med",parts)
    write(out/"terms.csv","sample mean_Gamma mean_log_speed mean_F_term mean_mass_term "
          "mean_projection_term",accounting)
    write(out/"sector_bins.csv","sample sector left right mass",hist)
    write(out/"sector_batches.csv","sample index acute_fraction q16 median q84 P_le_07",batches)
    write(out/"cdf.csv","variable sector archive_size draw_size cdf_gap",conditional_tests(saved,data))
    write(out/"sign.csv","sky_sign depth offset cross_x cross_y cross_z",check_sign(r))


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
