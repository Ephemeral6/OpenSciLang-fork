"""Explore disjoint axial bands and the effect of varying axial averaging length."""
from pathlib import Path
import sys
import numpy as np
from lines import ORDER, SIZES, basis, read, BASE, save
from summarize import totals, low_mode_sums


def main(parts,cache,out):
    band, cuts, ranks = [],[],[]
    for case,n in zip(ORDER,SIZES):
        W,b,_ = basis(cache,case)
        with np.load(parts/(case+".npz"),allow_pickle=False) as f:
            V,Q = f["v"], f["q"]
        freqs = np.abs(np.rint(np.fft.fftfreq(n)*n)).astype(int)
        for K in (4,8,16):
            v,q = V[:,:K],Q[:,:,:K]
            vhat,qhat = [np.fft.fft(a,axis=0,norm="forward") for a in (v,q)]
            target = low_mode_sums(qhat)
            full = low_mode_sums(qhat-vhat[:,None,:]*b["full"][None,:,None])
            power = np.bincount(freqs,weights=target)
            err = np.bincount(freqs,weights=full)
            for low,high in ((0,0),(1,4),(5,16),(17,64),(65,n//2)):
                mask = (freqs>=low) & (freqs<=high)
                energy = sum(target[mask])
                band.append(dict(case=case,K=K,lo=low,hi=high,
                                 fraction=energy/target.sum(),residual_share=full[mask].sum()/full.sum(),
                                 score=full[mask].sum()/energy))
            for top in (0,4,16,64):
                cuts.append(dict(case=case,K=K,retain_to=top,
                                 score=err[:top+1].sum()/power[:top+1].sum(),
                                 retained=power[:top+1].sum()/power.sum()))
            # Assess the reported angular offset at z=0 against all positions.
            cross = (q.conj()*v[:,None,:]*b["full"][None,:,None]).sum(axis=1)
            rotator = np.exp(2j*np.pi/18432*57*np.arange(1,K+1))
            good = np.real(cross @ (rotator-1))>0
            d = np.zeros(n//2+1,complex)
            d[1:K+1] = cross.sum(axis=0)
            best = int(np.argmax(np.fft.irfft(d,n=n,norm="forward")))
            loss = totals(v,q,b)[0]
            single = loss["full"]/loss["target"]
            ranks.append(dict(case=case,K=K,improved=int(good.sum()),angular_optimum=best if best<n//2 else best-n,
                              mean_ratio=single.mean(),n_at_most_first=np.sum(single<=single[0]),
                              avg_z0_target=loss["target"][0]/loss["target"].mean()))
            # A sharp axial projection retaining m=0 commutes with the fixed predictor.
            assert abs(sum(err)/sum(power)-sum(loss["full"])/sum(loss["target"]))<1e-11
    save(out/"axial.csv",band)
    save(out/"sharp.csv",cuts)
    save(out/"ranks.csv",ranks)


if __name__=="__main__":
    main(*map(Path,sys.argv[1:]))
