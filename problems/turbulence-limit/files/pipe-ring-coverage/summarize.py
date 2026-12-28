"""Scores for all positions, cyclic windows, and orthogonal streamwise pieces."""
from pathlib import Path
import sys
import numpy as np

from lines import basis, save, ORDER, SIZES, LENGTHS, BASE, read


def moving(x,w):
    if w==1:
        return x
    if w==len(x):
        return x.mean(axis=0,keepdims=True)
    t = np.concatenate((x,x[:w-1]))
    sums = np.concatenate((np.zeros_like(t[:1]),np.cumsum(t,axis=0)),axis=0)
    return (sums[w:]-sums[:-w])/w


def line_errors(x):
    return np.sum(x.real**2+x.imag**2,axis=(1,2))


def totals(v,q,B):
    den = line_errors(q)
    per = {"target":den}
    for lab in ("height","full","reverse","amp_only"):
        per[lab] = line_errors(q-v[:,None,:]*B[lab][None,:,None])
    return per, {k:np.sum(z)/np.sum(den) for k,z in per.items() if k!="target"}


def low_mode_sums(x):
    return np.sum(abs(x)**2,axis=(1,2))


def fourier_window(x,w):
    # Averaging w successive lines before squaring multiplies spectral power
    # by the squared normalized Dirichlet kernel. Set the full-period case exactly.
    n = len(x)
    t = np.fft.fftfreq(n)
    gain = (np.sinc(t*w)/np.sinc(t))**2 if w<n else (t==0)
    return np.dot(gain,x)


def compare(parts,cache,out):
    out.mkdir(exist_ok=True,parents=True)
    summaries,windows,splits,starts,curves,checks = [],[],[],[],[],[]
    for case,n in zip(ORDER,SIZES):
        W,B,_ = basis(cache,case)
        with np.load(parts/(case+".npz"),allow_pickle=False) as f:
            V,Q,E,err = [f[k] for k in ("v","q","H","err")]
        for K in (4,8,16):
            v,q = V[:,:K],Q[:,:,:K]
            per,ratios = totals(v,q,B)
            t=per["target"]
            norm = t.sum()
            a = per["full"]/t
            shifts = np.exp(2j*np.pi*57*np.arange(1,K+1)/18432.)
            delayed=totals(v*shifts,q,B)[1]["full"]
            summaries.append(dict(case=case,N=n,K=K,power=norm/n,**ratios,
                                  p10=np.quantile(a,.1),median=np.median(a),p90=np.quantile(a,.9),
                                  first=a[0],at_most_first=int(np.sum(a<=a[0])),
                                  below_zero=int(np.sum(a<1)),beats_amp=int(np.sum(per["full"]<per["amp_only"])),
                                  beats_height=int(np.sum(per["full"]<per["height"])),delay57=delayed))
            print(case,K, *[round(float(x),5) for x in (a[0],np.mean(a<=a[0]),np.median(a),
                  ratios["full"],ratios["height"],ratios["amp_only"],np.mean(a<1),delayed)],flush=True)
            for lo,hi in ((0,n//2),(n//2,n)):
                starts.append(dict(case=case,K=K,lo=lo,hi_excluded=hi,**totals(v[lo:hi],q[lo:hi],B)[1]))
            r = q-v[:,None,:]*B["full"][None,:,None]
            qhat = low_mode_sums(np.fft.fft(q,axis=0,norm="forward"))
            rhat = low_mode_sums(np.fft.fft(r,axis=0,norm="forward"))
            assert abs(qhat.sum()-t.mean())<1e-11
            assert abs(rhat.sum()-per["full"].mean())<1e-11
            vv = v.mean(axis=0,keepdims=True)
            qq = q.mean(axis=0,keepdims=True)
            m0 = totals(vv,qq,B)[1]
            rest = totals(v-vv,q-qq,B)[1]
            assert abs(rest["full"]-rhat[1:].sum()/qhat[1:].sum())<1e-9
            fraction = qhat[0]/qhat.sum()
            for tag,score in (("mean",m0),("other",rest)):
                splits.append(dict(case=case,K=K,part=tag,mean_fraction=fraction,**score))
            for lab,val in ratios.items():
                assert abs(val-fraction*m0[lab]-(1-fraction)*rest[lab])<1e-10
            largest = 0.
            for div in (0,128,64,32,16,8,4,2,1):
                w = n//div if div else 1
                u,h = moving(v,w),moving(q,w)
                sums,scores = totals(u,h,B)
                independent = fourier_window(rhat,w)/fourier_window(qhat,w)
                gap = abs(scores["full"]-independent)
                largest = max(gap,largest)
                assert gap < 1e-9
                windows.append(dict(case=case,K=K,width=w,length_R=15*w/n,**scores,
                                    mean_fraction=qhat[0]/fourier_window(qhat,w),gap=gap))
            checks.append(dict(case=case,K=K,prior_velocity=err[0],intersection=err[1],max_window_gap=largest))
            if K==4:
                for j in range(128):
                    block=slice(j*(n//128),(j+1)*(n//128))
                    curves.append(dict(case=case,block=j,lines=n//128,
                                       mean_ratio=np.sum(per["full"][block])/np.sum(t[block]),
                                       predicted=np.mean(abs(v[block,:])**2),target=t[block].mean()))
    for file,table in (("scores",summaries),("windows",windows),("halves",starts),
                       ("split",splits),("audit",checks),("blocks",curves)):
        save(out/(file+".csv"),table)


if __name__ == "__main__":
    compare(*map(Path,sys.argv[1:]))
