"""Group the resolved terms without refitting a slope."""
from pathlib import Path
import sys
import numpy as np
from bands import read, save, PRIOR, ORDER, SIZES


def grouping(d, method):
    if method == "individual":
        return d.copy()
    if method == "two":
        return np.stack([d[0], d[1:].sum(axis=0)])
    if method == "dyadic":
        start = np.array([0]+[1 << k for k in range((len(d)-1).bit_length())])
        return np.add.reduceat(d, start, axis=0)
    raise ValueError(method)


def theory(x):
    # Each group undergoes one independent circular shift. At positive harmonics
    # k < N/2, off-diagonal products average to zero. In a squared aggregate
    # only the same k with reversed ordered group indices survives.
    p = abs(x)**2
    sm = np.sum(p, axis=0)
    var = np.sum(sm**2-np.sum(p*p, axis=0))
    return float(sum(sm)), float(max(0., var))


def alignment(v, e, N):
    h = np.zeros(N//2+1, complex)
    h[1:len(v)+1] = v.conjugate()*e/2
    scores = np.fft.irfft(h, n=N, norm="forward")
    target = np.vdot(v, e).real
    assert abs(scores[0]-target) < 1e-12
    assert abs(scores.mean()) < 1e-12
    assert abs(scores.var()-np.sum(abs(v*e)**2)/2) < 1e-11
    eps = 1e-12*max(abs(scores))
    return target, int(sum(scores >= target-eps)), int(sum(abs(scores) >= abs(target)-eps)), scores


def power(z):
    return np.vdot(z, z).real


def holm(values):
    order = np.argsort(values)
    v = np.minimum(1., np.maximum.accumulate(np.array(values)[order]*np.arange(len(values),0,-1)))
    return v[order.argsort()]

def main(parts, out):
    out.mkdir(parents=True, exist_ok=True)
    coeff, summary, uncertainty, audits, bands, primary = [], [], [], [], [], {}
    for case, n in zip(ORDER, SIZES):
        for axis in ("theta", "z"):
            tag = case+"_"+axis
            with np.load(parts/(tag+".npz"), allow_pickle=False) as data:
                D, V, Q, err = [data[k] for k in ("d","v","q","error")]
            assert D.shape == (n//2+1,17)
            primary[tag] = D[:,1:5]
            audits.append(dict(case=case, axis=axis, N=n, transverse=len(D),
                               err_velocity=err[0], err_square=err[1], err_parts=err[2],
                               err_fluctuations=err[3], err_variance=err[4]))
            grouped = grouping(D, "dyadic")
            for j, b in enumerate(grouped):
                low = 0 if j == 0 else 2**(j-1)
                high = min(n//2, 2*low-1) if low else 0
                for h in range(1,17):
                    bands.append(dict(case=case, axis=axis, lo=low, hi=high, k=h, re=b[h].real,
                                      im=b[h].imag, projection=(V[h-1].conjugate()*b[h]).real,
                                      base=b[0].real))
            for K in (4,8,16):
                v, q, d = V[:K], Q[:K], D[:,1:K+1]
                z, e = d[0], d[1:].sum(axis=0)
                total, u2 = power(q), power(v)
                c0 = np.vdot(v,z).real
                c1, pos, both, scores = alignment(v,e,n)
                assert abs(c0+c1-np.vdot(v,q).real) < 1e-12
                y0, y1, yx = power(z)/total, power(e)/total, 2*np.vdot(z,e).real/total
                assert abs(y0+y1+yx-1) < 1e-11
                summary.append(dict(case=case, axis=axis, K=K, q2=total, u2=u2,
                                    A=y0, B=y1, X=yx, C0=c0, Cplus=c1,
                                    slope0=c0/u2, slope_plus=c1/u2, slope=(c0+c1)/u2,
                                    cosine0=c0/np.sqrt(power(z)*u2), cosine_plus=c1/np.sqrt(power(e)*u2),
                                    plus_fraction=c1/(c0+c1), shifts=n, tail_upper=pos, tail_abs=both,
                                    p_upper=pos/n, p_abs=both/n, sd=scores.std(),
                                    max_shift=int(np.argmax(scores)), max_score=scores.max()))
                for kind in ("individual","dyadic","two"):
                    pool = grouping(d, kind)
                    for include in (True,False):
                        x = pool if include else pool[1:]
                        mu, var = theory(x)
                        obs = power(x.sum(axis=0))
                        uncertainty.append(dict(case=case, axis=axis, K=K, kind=kind,
                                                include_zero=int(include), groups=len(x), measured=obs,
                                                expected=mu, variance=var, ratio=obs/mu))
                for threshold in (1,2,4,8,16,32,64,128,256,512,1024,2048,4096):
                    if threshold > n//2:
                        continue
                    tail = d[threshold:].sum(axis=0)
                    num = np.vdot(v,tail).real
                    coeff.append(dict(case=case,axis=axis,K=K,first=threshold,
                                      slope=num/u2, signed_fraction=num/c1,
                                      cosine=num/np.sqrt(u2*power(tail)), energy=power(tail)))
    for K in (4,8,16):
        group = [r for r in summary if r["K"] == K]
        for name in ("upper","abs"):
            corrected = holm([r["p_"+name] for r in group])
            for r, p in zip(group,corrected):
                r["holm_"+name] = p
        if K == 4:
            for r in group:
                print(r["case"], r["axis"], *[round(float(r[k]),6)
                       for k in ("A","B","X","slope0","slope_plus","cosine_plus","p_upper","holm_upper")])
    save(out/"resolved.csv", summary)
    save(out/"audit.csv", audits)
    save(out/"dyadic.csv", bands)
    save(out/"tails.csv", coeff)
    save(out/"moments.csv", uncertainty)
    np.savez_compressed(out/"primary.npz", **primary)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
