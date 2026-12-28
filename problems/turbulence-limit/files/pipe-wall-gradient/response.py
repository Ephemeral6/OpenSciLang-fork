"""No-slip wall-gradient proxies and fixed-coefficient tests along each ring."""
from pathlib import Path
import sys
import numpy as np
from plane import load, line, save, FIELD, GRID, HASH, PROFILE, N, RE


def grad_coeff(y):
    # Interpolate the polynomial u(y)/y to zero through strictly positive nodes.
    a = np.asarray(y)
    return np.array([np.prod(-np.delete(a,j)/(x-np.delete(a,j)))/x for j,x in enumerate(a)])


def velocity_coeff(x, mean, target, order):
    i = np.argmin(abs(x-target))
    w = order//2
    use = np.arange(i-w,i+w+1)
    assert min(use)>=0 and max(use)<len(x)
    scaled = x[use]-target
    M = np.vander(scaled,increasing=True)
    u,du = np.linalg.solve(M, mean[use])[:2]
    return u, du


def energy(v):
    return np.vdot(v,v).real


def evaluate(target, shear, u, du, t):
    full = (u+t*du)/2
    small = u/2
    actual = energy(target)
    power = energy(shear)
    cross = np.vdot(shear,target)
    best = cross.real/power
    f = energy(target-full*shear)/actual
    assert abs(f-(1+full*(full*power-2*cross.real)/actual)) < 1e-10
    return dict(height=t,U=u,gradient=du,predict=full,observed=best,imag=cross.imag/power,
                U2=actual, T2=power, correlation=cross.real/np.sqrt(actual*power),
                score_full=f, score_amp=energy(target-small*shear)/actual,
                score_best=energy(target-best*shear)/actual,
                score_reverse=energy(target+full*shear)/actual)


def main(plane,dns,shell,out):
    out.mkdir(parents=True,exist_ok=True)
    y, weights, a, p = load(plane,dns)
    z = line(shell)
    ls = int(np.argmin(abs(y-7.77)))
    lp = int(np.argmax(p[:,3]))
    assert ls == 16 and lp == 20 and 5 <= p[lp,0] <= 40
    assert np.all(z[0]==a[ls])
    # A unique extreme pins a cyclic shift if the same ring matches.
    assert np.sum(z[0] == np.max(z[0])) == 1
    assert not np.array_equal(z[0],np.roll(z[0][::-1],2*np.argmax(z[0])+1))
    bulk = weights @ a.mean(axis=1)
    checks, terms, scores, wall, extrema = [], [], [], [], []
    for j, v in enumerate([*z,np.roll(z[0],1),a[ls-1],a[ls+1]]):
        d = v-a[ls]
        checks.append(dict(test=("line1","line2","line3","one_shift","inner_y","outer_y")[j],
                           equal=int(np.sum(v==a[ls])),max_abs=max(abs(d)), rms=np.sqrt(np.mean(d*d)),
                           mean=v.mean(), variance=v.var(), bulk=bulk, implied_Re_b=2*RE*bulk))
    save(out/"intersection.csv",checks)
    save(out/"sources.csv",[dict(file=n,sha256=h) for n,h in HASH.items()])
    first = a[0]/y[0]
    hats = np.fft.rfft(a[:110],axis=1,norm="forward")[:,1:129]
    assert y[109] > 100
    for used in (1,2,3,4):
        w = grad_coeff(y[:used])
        shear = w @ a[:used]
        h = np.fft.rfft(shear,norm="forward")[1:129]
        assert np.max(abs(h-w @ hats[:used])) < 1e-12
        wall.append(dict(nodes=used,mean=shear.mean(),sd=shear.std(),minimum=min(shear),
                         maximum=max(shear),negative=np.count_nonzero(shear < 0),
                         vs1=np.std(shear-first), negative_changes=np.count_nonzero((shear<0)!=(first<0))))
        for i in np.where((y>=.12)&(y<=100))[0]:
            if i>=len(hats):
                raise ValueError("insufficient radius range")
            for order in (3,5):
                u,du = velocity_coeff(p[:,0],p[:,1],y[i],order)
                for K in (4,8,16,32,64,128):
                    v = hats[i,:K]
                    record = evaluate(v,h[:K],u,du,y[i])
                    scores.append(dict(stencil=used,order=order,ring=i+1,K=K,**record))
                    if used==2 and order==3:
                        if K==4 or i in (ls,lp):
                            print(i+1,K,*[round(float(record[k]),6) for k in
                                  ("height","predict","observed","correlation","score_full","score_amp")])
                        if i in (ls,lp) and K==128:
                            for m,(A,T) in enumerate(zip(v,h),1):
                                terms.append(dict(ring=i+1,k=m,velocity_re=A.real,velocity_im=A.imag,
                                                  shear_re=T.real,shear_im=T.imag,
                                                  square_error=abs(A-record["predict"]*T)**2))
        if used == 2:
            for j in range(41):
                extrema.append(dict(ring=j+1, yplus=y[j],mean=a[j].mean(),variance=a[j].var(),
                                    minimum=min(a[j]),negative=np.sum(a[j]<0)))
    save(out/"wall.csv",wall)
    save(out/"scores.csv",scores)
    save(out/"modes.csv",terms)
    save(out/"rings.csv",extrema)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
