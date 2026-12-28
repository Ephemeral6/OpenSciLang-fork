"""Independent checks of wall stencils, fit crossings and area quadrature."""
from pathlib import Path
import sys
import numpy as np
from plane import load, save, N, RE
from response import velocity_coeff, grad_coeff, evaluate
from sensitivity import spectral, energy


def exact_slopes(y):
    # Fit the no-slip polynomial directly in monomials from y^1 upward.
    M = np.column_stack([y**k for k in range(1,len(y)+1)])
    return np.linalg.inv(M)[0]


def controls(y):
    rows = []
    xi = np.arange(128)*2*np.pi/128
    tau = 1+.3*np.cos(xi)+.2*np.sin(3*xi)
    for d in range(1,5):
        a = y[:d]
        U = np.outer(a,tau)
        for j in range(2,d+1):
            U += np.outer(a**j,np.cos(j*xi)/j)
        w = grad_coeff(a)
        f = w @ U
        assert max(abs(w-exact_slopes(a))) < 1e-9
        assert max(abs(f-tau)) < 1e-12
        rows.append(dict(nodes=d,max_abs=max(abs(f-tau)),l1=sum(abs(w)),weighted_l1=sum(abs(w*a))))
    # U(t) = 4t-t^2 at t=1, so B=(3+2)/2=2.5 and A=1.5.
    t = np.array([.5,.85,1.,1.3,1.6])
    u,du = velocity_coeff(t,4*t-t**2,1.,3)
    h = spectral(tau)[:4]
    for f, key in [(2.5,"score_full"),(1.5,"score_amp"),(-2.5,"score_reverse")]:
        val = evaluate(f*h,h,u,du,1.)
        assert val[key] < 1e-25
        assert all(val[k] > .01 for k in ("score_full","score_amp","score_reverse") if k!=key)
    return rows


def main(raw,dns,out):
    y,weights,a,p = load(raw,dns)
    # Recover face positions recursively, then integrate the same annuli
    # as midpoint-radius times radial thickness. Include a constant-flow check.
    centers = 1-y/RE
    edges = [1.]
    for z in centers:
        edges.append(2*z-edges[-1])
    mid = 2*centers*(-np.diff(edges))
    assert max(abs(mid-weights)) < 1e-12 and abs(sum(mid)-1) < 1e-12
    assert abs(mid @ a.mean(axis=1)-weights @ a.mean(axis=1)) < 1e-10
    save(out/"controls.csv",controls(y))
    checks = []
    for j in (16,20):
        bands = spectral(a[j])
        power = np.cumsum(abs(bands)**2)
        for n in (1,2,3,4):
            wall = exact_slopes(y[:n]) @ a[:n]
            shear = spectral(wall)
            for q in (3,5):
                sl = slice(j-q//2,j+q//2+1)
                coef = np.polynomial.Polynomial.fit(p[sl,0],p[sl,1],deg=q-1)
                U,Uy = coef(y[j]),coef.deriv()(y[j])
                for c in (1., 1/wall.mean()):
                    A,B = U/2,(U+y[j]*Uy)/2
                    full, amp = [np.cumsum(abs(bands-c*f*shear)**2)/power for f in (B,A)]
                    win = full < amp
                    changes = np.flatnonzero(np.diff(win))+2
                    end = (np.flatnonzero(~win[1:])[0]+1) if not np.all(win[1:]) else len(win)
                    checks.append(dict(ring=j+1,stencil=n,order=q,stress_factor=c,
                                       changes=" ".join(map(str,changes)),wins=sum(win),
                                       end_first_winning_run=end,score4=full[3],amp4=amp[3],
                                       score128=full[127],amp128=amp[127]))
                    if n==2 and q==3 and c==1.:
                        expected = [2] if j==16 else [2,112]
                        assert list(changes)==expected
    for i in (17,21):
        print(i, [(v["stencil"],v["order"],round(v["stress_factor"],4),v["changes"])
                   for v in checks if v["ring"]==i])
    save(out/"thresholds.csv",checks)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
