"""First-order wall-scale response of a smooth high-pass azimuthal variance."""
from pathlib import Path
import sys
import numpy as np

from archive import CASES, SHELL, SPLIT, read, save

LENGTHS = np.array([50.,100.,200.,400.,800.,1600.])
MODELS = ["zero","amp","height","full","reverse","amp_only","width_only","oracle"]


def stencil(y,t,method):
    j = np.argmin(abs(y-t))
    central = 2 if method == "quintet" else 1
    ids = np.arange(j-central, j+central+1)
    if method == "secant":
        ids = ids[::2]
    d = y[ids]-t
    # Solve the polynomial moment equations about the shell, in wall units.
    M = np.vander(d, increasing=True).T
    w = np.linalg.solve(M, np.eye(len(ids))[:,:2])
    return ids, w


def filter_bank(s,r):
    u = s**r
    w = u/(1+u)
    return w, r*w*(1-w)


def predict(t, y, E, profile, L=LENGTHS, radius=1., r=4, method="triple", keep=1.):
    # L is a vector of wavelengths in wall units. Radius here is a circumference
    # convention in units of the global viscous length.
    ids, w = stencil(y,t,method)
    e, ey = w.T @ E[ids]
    ids, w = stencil(profile[:,0],t,method)
    U, Uy = w.T @ profile[ids,1]
    denominator = U+t*Uy
    assert denominator > 0
    s = np.outer(L,np.arange(1,E.shape[1]+1))/(2*np.pi*radius)
    W, drift = filter_bank(s,r)
    W[:,int(E.shape[1]*keep):] = 0.
    drift[:,int(E.shape[1]*keep):] = 0.
    H, Y, J = W @ e, t*(W @ ey), drift @ e
    assert np.all(H>0)
    B = {"zero":0*H, "amp":2*H/denominator, "height":(2*H+Y)/denominator,
         "full":(2*H+Y+J)/denominator, "reverse":(2*H+Y-J)/denominator,
         "amp_only":2*H/U, "width_only":(2*H+J)/denominator}
    return W, B, (U, Uy, H, Y, J)


def score(V,D,W,B):
    q = W @ D
    vu = float(np.vdot(V,V).real)
    F = np.real(q @ V.conj())
    current = np.sum(abs(q)**2,axis=1)
    best = F/vu
    B = dict(B,oracle=best)
    rms = {}
    for lab,b in B.items():
        err = np.sum(abs(q-b[:,None]*V)**2,axis=1)
        assert max(abs(err-(current-2*b*F+vu*b*b))) < 1e-11
        rms[lab] = err
    return B, rms, vu


def inputs(c, cache, parts):
    with np.load(cache/(c+".npz"),allow_pickle=False) as f:
        t, y, E, U, re, radius = (f[k] for k in ("t","y","E","profile","Re","radius"))
    with np.load(SPLIT/"primary.npz",allow_pickle=False) as d:
        d4 = d[c+"_z"][1:]
    modes = [r for r in read(SHELL/"modes.csv") if r["case"]==c and int(r["n_theta"])==0]
    assert [int(r["m_z"]) for r in modes] == list(range(1,17))
    v = np.array([complex(float(r["u_real"]),float(r["u_imag"])) for r in modes])
    if parts:
        with np.load(parts/(c+"_z.npz"),allow_pickle=False) as f:
            d = f["d"][1:,1:]
        assert np.allclose(d[:,:4],d4,rtol=1e-11,atol=1e-13)
    else:
        d = d4
    return float(t),y,E,U,float(re),float(radius),v,d


def main(cache, out, parts=None):
    out.mkdir(exist_ok=True,parents=True)
    many, run, single = [], [], []
    for c in CASES:
        t,y,E,U,re,rad,V,D = inputs(c,cache,parts)
        # Vary one choice at a time and then jointly for the stencil and rolloff.
        choices = [("primary",4,"triple",1.,1.,4),("local_radius",4,"triple",rad,1.,4),
                   ("cut_nyquist",4,"triple",1.,.8,4)]
        choices += [(f"order{r}_{m}",r,m,1.,1.,4) for m in ("triple","secant","quintet")
                    for r in (2,4,8) if (r,m)!=(4,"triple")]
        if parts:
            choices.extend([(f"K{k}",4,"triple",1.,1.,k) for k in (8,16)])
        for label,r,method,scale,keep,K in choices:
            W, coeff, (u,uy,H,Y,J) = predict(t,y,E,U,LENGTHS,re*scale,r,method,keep)
            b, err, vu = score(V[:K],D[:,:K],W,coeff)
            denom = err["zero"].sum()
            values = {m:err[m].sum()/denom for m in MODELS}
            run.append(dict(case=c, method=label, wall_distance=t, re_tau=re, K=K, r=r,
                            mean=u, mean_gradient=uy, velocity_power=vu,
                            zero_power=denom, **values))
            if label == "primary":
                print(c,"slopes",np.round(b["full"],4),np.round(b["oracle"],4))
                print(c,"errors",*(round(float(z),5) for z in values.values()))
                for i,l in enumerate(LENGTHS):
                    many.append(dict(case=c, length=l, H=H[i], Y=Y[i], J=J[i],
                                **{"b_"+m:b[m][i] for m in MODELS},
                                **{"err_"+m:err[m][i] for m in MODELS}))
                for k in range(K):
                    mask = np.arange(K)!=k
                    alt, err2, _ = score(V[:K][mask],D[:,:K][:,mask],W,coeff)
                    single.append(dict(case=c, omitted=k+1,
                                  **{m:err2[m].sum()/err2["zero"].sum() for m in MODELS}))
    save(out/"by_case.csv", run)
    save(out/"by_scale.csv", many)
    save(out/"omit.csv", single)
    means = []
    for scheme in dict.fromkeys(x["method"] for x in run):
        for sel in ("BCDEFG","CDEFG","BDEG","DEG","DEF","BCDEF"):
            group = [x for x in run if x["method"]==scheme and x["case"] in sel]
            row = dict(method=scheme, cases=sel, **{m:np.mean([a[m] for a in group]) for m in MODELS})
            means.append(row)
            if scheme=="primary":
                print(sel,*(round(float(row[m]),5) for m in MODELS))
    save(out/"groups.csv", means)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
