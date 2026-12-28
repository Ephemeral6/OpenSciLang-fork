"""Input checks and static inspection of source texts. No downloaded code is run."""
from pathlib import Path
import ast
import hashlib
import sys
from math import exp,log
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"wide-thermal-36"))
from orbit_data import ARCH,inputs,write,catalog,rows

JOB="jobMCMCfit_wb3Dafree_basic.py"
FIT="MCMCwb3D_general_afree.py"
DIGEST={JOB:"d9065be313052c7f8e2bcc466084f35f1493b04d72741901ebb7c15e2e270735",
        FIT:"e3def179c48014e0a5e311fc781b255ddbcb99727d310e51ed285a8a31d61b12"}


def load(root):
    raw=list(catalog(root,ARCH).values())
    systems,groups=inputs(root)
    views=[]
    for r,t in zip(systems,raw):
        distance=float(t["d_A[pc]"])
        width=float(t["d_A_err[pc]"])/distance
        rho=distance/r.d
        s_cat=1000.*float(t["s[kau]"])
        assert r.s>0 and 0<width<.003
        assert .99<rho<1.01 and .99<s_cat/(r.s*rho)<1.01
        views.append((r,rho,width,s_cat))
    assert len(views)==75
    return views,groups


def inspect(root):
    texts={}
    for name,h in DIGEST.items():
        raw=(root/name).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==h
        texts[name]=raw.decode("utf-8")
    prior=next(v for v in ast.parse(texts[FIT]).body if isinstance(v,ast.FunctionDef)
               and v.name=="log_prior")
    # Inspect the arguments in every if guard. Check the formula separately.
    guards=[(v.lineno,ast.unparse(v.test)) for v in ast.walk(prior) if isinstance(v,ast.If)]
    assert len(guards)==3 and not any({"A","log10a"} & {
        a.id for a in ast.walk(v.test) if isinstance(a,ast.Name)}
        for v in ast.walk(prior) if isinstance(v,ast.If))
    for name,terms in ((FIT,("A = np.log(10**log10a)","lp_A = np.log(c) - 0.6*np.maximum(A,Abreak)",
                            "lp_A = 0","rp_err = rp_obs*d_A_err/d_A","logrp-1, logrp+2.5")),
                       (JOB,("logrp = np.log(rp[iwb])","aprioropt=False","distopt=True"))):
        assert all(v in texts[name] for v in terms)
    print("prior if guards",guards)


def constant(s_kau):
    # Convert to a weight with value 1 below the knee. The corresponding
    # constant differs from the source's c by a factor 5**(-0.6).
    l=log(s_kau)-1.
    h=log(s_kau)+2.5
    u=log(5.)
    assert l<h and h>u
    if l<u:
        total=(u-l)+(1-exp(-.6*(h-u)))/.6
    else:
        total=(exp(-.6*(l-u))-exp(-.6*(h-u)))/.6
    return l,h,1/total


def main(root,out):
    from scipy.integrate import quad
    out.mkdir(parents=True,exist_ok=True)
    inspect(root)
    info,groups=load(root)
    meta=[]
    probe=[]
    raw=list(catalog(root,ARCH).values())
    for (r,ratio,noise,s),row in zip(info,raw):
        nominal=r.s*ratio
        lo,hi,c=constant(s/1000.)
        knee=log(5.)
        def w(A):
            return c*exp(-.6*max(0.,A-knee))
        assert abs(quad(w,lo,hi,points=[knee] if lo<knee else [])[0]-1.)<1e-10
        assert .8*nominal/(1.999*s)>exp(-1.)
        for name,A in (("below",lo-1),("inside",(lo+hi)/2),("above",hi+1)):
            probe.append([r.i,name,A,w(A),w(A)*int(lo<A<hi)])
        meta.append([r.i,row["source_id_A"],row["source_id_B"],int(r.i in groups["v5"]),
                     int(r.i in groups["st"]),r.mass,r.d,r.s,nominal,s,noise,
                     lo,hi,exp(lo),exp(hi),c,*r.y,*r.sigma,r.ell*r.s,r.width*r.s])
    write(out/"input.csv","id gaia_a gaia_b v5 st mass_solar distance_pc s_mean_au s_A_au "
          "s_cat_au relative_error log_lower log_upper lower_kau upper_kau constant_scaled "
          "vx_ms vy_ms vz_ms ex_ms ey_ms ez_ms depth_au depth_error_au",meta)
    write(out/"support.csv","id location ln_a_kau weight_unbounded weight_bounded",probe)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
