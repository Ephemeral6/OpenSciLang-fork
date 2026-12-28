"""Compute same-case, off-axis and held-case fits for the shell Fourier coefficients."""
import csv
import math
from pathlib import Path
import sys

import numpy as np

from fetch import ORDER
from shell import save


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def slopes(u, q):
    s = np.vdot(u, q)
    return s/np.vdot(u,u).real, abs(s)/np.sqrt(np.vdot(q,q).real*np.vdot(u,u).real)


def tails(r):
    # Nominal two-sided tail for 2 sum(r) under chi-square with 2 len(r) d.f.
    t = math.fsum(r)
    p = math.fsum(math.exp(-t+k*math.log(t)-math.lgamma(k+1)) for k in range(len(r)))
    return 2*min(p, 1-p)


def selection(m, n):
    axis = ((m == 0) | (n == 0))
    full = (n <= 4) & (abs(m) <= 8)
    mixed = full & ~axis
    assert full.sum() == 76 and mixed.sum() == 64
    return {"full76": full, "mixed64": mixed, "sides12": full & axis}


def group(u, q, g, fixed, beta):
    z = beta*u
    residual = q-z
    scale = float(sum(g))
    M = abs(q)**2
    C = sum(abs(z)**2)/scale
    R = sum(abs(residual)**2)/scale
    X = 2*np.vdot(z, residual).real/scale
    assert abs(C+R+X-sum(M)/scale) < 3e-12
    return dict(n_modes=len(g), beta=beta,
                rms=np.sqrt(np.mean(M)), ratio=np.mean(M/g), p_model=tails(M/g),
                total=sum(M)/scale, phase_fraction=sum(fixed)/scale,
                coherent=C, residual=R, cross=X, residual_ratio=np.mean(abs(residual)**2/g),
                reduction=1-sum(abs(residual)**2)/sum(M), max_share=max(M)/sum(M),
                corr=slopes(u,q)[1])


def main(parts, out):
    blocks = {}
    estimates, fits, summary, leaders, modes = [], [], [], [], []
    for case in ORDER:
        t = read(parts/(case+"_run.csv"))[0]
        top = read(parts/(case+"_leaders.csv"))
        a = read(parts/(case+"_modes.csv"))
        leaders.extend(top)
        modes.extend(a)
        p2, p4, t2, t4 = [float(t[k]) for k in ("sumP2", "sumP4", "selfP2", "selfP4")]
        estimate = p2-t2/3
        # Estimated variance of the corrected G0 under independent Gaussian pairs.
        var = (p4-t4)*5/3 + t4*4/9*96/105
        summary.append(dict(**t, sqrt_G0=np.sqrt(p2), sqrt_corrected=np.sqrt(estimate),
                            relative_se=np.sqrt(var)/estimate,
                            eff=p2**2/p4/2, top10=sum(float(v["share_G0"]) for v in top[:10])))
        m, n = [np.array([int(v[k]) for v in a]) for k in ("m_z","n_theta")]
        u, q = [np.array([complex(float(v[k+"_real"]),float(v[k+"_imag"])) for v in a])
                for k in ("u", "q")]
        g, ph = [np.array([float(v[k]) for v in a]) for k in ("G","phase")]
        B = {}
        for label, mask in selection(m, n).items():
            beta, cor = slopes(u[mask], q[mask])
            B[label] = beta.real
            explicit = np.linalg.lstsq(np.r_[u[mask].real, u[mask].imag][:, None],
                                       np.r_[q[mask].real,q[mask].imag],rcond=None)[0]
            assert abs(beta.real-explicit[0]) < 2e-12
            fits.append(dict(case=case, fitted=label, real=beta.real, imag=beta.imag, corr=cor))
        blocks[case] = (m, n, u, q, g, ph, B)
    for case in ORDER:
        m, n, u, q, g, ph, B = blocks[case]
        B["other5"] = np.mean([v[-1]["full76"] for k,v in blocks.items() if k != case])
        masks = {"mixed64": selection(m,n)["mixed64"]}
        for label, h, k in (("theta",n,m), ("z",m,n)):
            for limit in (4,8,16):
                masks[label+str(limit)] = (h > 0) & (h <= limit) & (k == 0)
            for omit in range(1,5):
                masks[label+"_drop"+str(omit)] = masks[label+"4"] & (h != omit)
        for fitted, beta in B.items():
            for lab, mask in masks.items():
                s = group(u[mask], q[mask], g[mask], ph[mask], beta)
                estimates.append(dict(case=case, fit=fitted, test=lab, **s))
                if fitted == "full76" and lab in ("theta4","z4","mixed64"):
                    print(case, lab, *[round(float(s[k]), 5) for k in
                          ("beta","ratio","p_model","total","coherent","residual","cross","reduction")])
    save(out/"runs.csv", summary)
    save(out/"leaders.csv", leaders)
    save(out/"modes.csv", modes)
    save(out/"fits.csv", fits)
    save(out/"comparisons.csv", estimates)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
