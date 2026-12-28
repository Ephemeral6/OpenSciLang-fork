"""Check cyclic windows, residuals and spectral reduction on artificial signals."""
from pathlib import Path
import sys
import numpy as np

from lines import reduce_lines, save
from summarize import moving, fourier_window, low_mode_sums, totals


def main(out):
    n=128
    i,x=np.indices((n,n))*2*np.pi/n
    u=3+np.cos(x)+np.sqrt(2)*(1+.5*np.cos(2*x+i))*np.cos(30*x)
    lo = np.arange(1,n//2+1)
    W = np.array([lo>=10]*6,dtype=float)
    v,q,H = reduce_lines(np.split(u,4),W,n,32)
    assert max(abs(v[:,0]-.5))<1e-12
    assert max(abs(q[:,1,1]-.5*np.exp(1j*i[:,0])))<1e-12
    assert max(abs(H-1.125))<1e-12
    records = []
    rng=np.random.default_rng(448)
    test = rng.normal(size=(128,6,4))+1j*rng.normal(size=(128,6,4))
    for tag,a in (("random",test),("modulated",q),("constant",q[:1].repeat(n,axis=0))):
        f = low_mode_sums(np.fft.fft(a,axis=0,norm="forward"))
        for w in (1,2,7,17,64,127,128):
            ref = sum(np.roll(a,-k,axis=0) for k in range(w))/w
            val = moving(a,w)
            assert np.max(abs(ref-val))<1e-12
            direct = low_mode_sums(ref).mean()
            other = fourier_window(f,w)
            assert abs(other-direct)<1e-11
            records.append(dict(test=tag,w=w,direct=direct,spectral=other,gap=abs(direct-other)))
    # The same predictor exactly reproduces a field, and reverses its sign.
    b = np.arange(1.,7.)
    slopes = {name:b for name in ("height","full","reverse","amp_only")}
    target = v[:,None,:]*b[None,:,None]
    assert totals(v,target,slopes)[1]["full"]<1e-20
    assert abs(totals(v,-target,slopes)[1]["full"]-4)<1e-12
    save(out/"controls.csv",records)
    print("maximum window gap",max(r["gap"] for r in records))


if __name__=="__main__":
    main(Path(sys.argv[1]))
