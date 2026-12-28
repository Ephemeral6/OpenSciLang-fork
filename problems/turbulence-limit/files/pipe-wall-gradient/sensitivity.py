"""Angular scale checks, ablations, exact cyclic alignments and independent derivatives."""
from pathlib import Path
import sys
import numpy as np

from plane import load, save, N, RE
from response import evaluate, velocity_coeff, grad_coeff, energy


def wall_two(y,u):
    a,b = y[:2]
    return ((u[0]/a)*b-(u[1]/b)*a)/(b-a)


def spectral(a):
    return np.fft.rfft(a,norm="forward")[1:N//2]


def direct(a,K):
    t = 2*np.pi*np.arange(len(a))/len(a)
    return np.array([np.mean(a*np.cos(k*t))-1j*np.mean(a*np.sin(k*t))
                     for k in range(1,K+1)])


def circular(v,h,f):
    # Both actual and predicted fields contain only the harmonics under test.
    cross = np.zeros(N//2+1,dtype=complex)
    cross[1:len(h)+1] = v.conj()*h/2
    C = np.fft.irfft(cross,n=N,norm="forward")
    error = 1+(f**2*energy(h)-2*f*C)/energy(v)
    assert abs(error[0]-energy(v-f*h)/energy(v)) < 1e-12
    assert abs(np.mean(error)-(1+f*f*energy(h)/energy(v))) < 1e-12
    return np.count_nonzero(error<=error[0]+1e-12), int(error.argmin()), error.min()


def main(plane,dns,out):
    y,w,a,p = load(plane,dns)
    stress = wall_two(y,a)
    h = spectral(stress)
    assert np.max(abs(h[:128]-direct(stress,128))) < 1e-12
    cut, spans, omits, proxy, normalized = [],[],[],[],[]
    for i in (16,20):
        t = y[i]
        u,du = velocity_coeff(p[:,0],p[:,1],t,3)
        A, B = u/2,(u+t*du)/2
        v = spectral(a[i])
        assert np.max(abs(v[:128]-direct(a[i],128)))<1e-12
        num = np.cumsum(abs(v)**2)
        sf, sa = [np.cumsum(abs(v-factor*h)**2)/num for factor in (B,A)]
        win = sf < sa
        opt = np.cumsum((v*h.conj()).real)/np.cumsum(abs(h)**2)
        assert np.all(win == (opt > (A+B)/2))
        breaks = np.r_[0,np.flatnonzero(np.diff(win))+1,len(win)]
        for j,l in zip(breaks,breaks[1:]):
            spans.append(dict(ring=i+1, K_low=j+1,K_high=l,better="full" if win[j] else "amp",
                              crossing=(A+B)/2, fitted_first=opt[j],fitted_last=opt[l-1]))
        for k in (4,8,16,32,64,128):
            vis = 2*num[k-1]/a[i].var()
            for start in ([1,k//2+1] if k>4 else [1]):
                x, z = v[start-1:k], h[start-1:k]
                row = evaluate(x,z,u,du,t)
                err = energy(x-u*z)/energy(x)
                count,at,lowest = circular(np.r_[np.zeros(start-1),x],np.r_[np.zeros(start-1),z],B)
                cut.append(dict(ring=i+1,start=start,end=k,energy_fraction=2*energy(x)/a[i].var(),
                                cumulative_fraction=vis,score_shape=err,as_good=count,
                                argmin=at,min_score=lowest,**row))
            for drop in range(k):
                keep = np.arange(k)!=drop
                row = evaluate(v[:k][keep],h[:k][keep],u,du,t)
                omits.append(dict(ring=i+1, K=k,omitted=drop+1, **row))
            for f in (1.,1/stress.mean(),.999,1.001):
                normalized.append(dict(ring=i+1,K=k,stress_factor=f,
                                       **evaluate(v[:k],h[:k]*f,u,du,t)))
            # Restrict signed axial stress to the low band before taking a
            # square root. Its positivity is checked, not assumed.
            low = np.zeros(N//2+1,complex)
            low[:k+1] = np.r_[stress.mean(),h[:k]]
            x = np.fft.irfft(low,n=N,norm="forward")
            assert x.min()>0
            delta_a = spectral(np.sqrt(x))[:k]
            result = energy(v[:k]-2*B*delta_a)/energy(v[:k])
            proxy.append(dict(ring=i+1,K=k,min_filtered=x.min(),max_filtered=x.max(),
                              score_sqrt=result,score_linear=sf[k-1]))
    save(out/"bands.csv",cut)
    save(out/"crossings.csv",spans)
    save(out/"omit.csv",omits)
    save(out/"normalization.csv",normalized)
    save(out/"sqrt.csv",proxy)
    print(spans[:12],len(spans))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
