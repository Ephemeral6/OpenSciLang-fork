"""Reduce every instantaneous shell into angular energy harmonics at each z."""
from pathlib import Path
import sys
import numpy as np

BASE = Path(__file__).resolve().parent.parent
sys.path[0:0] = [str(BASE/"pipe-shell-g"),str(BASE/"pipe-shell-response")]
from shell import shell, save
from fetch import SIZES, ORDER
from model import LENGTHS, predict
from archive import read


def basis(cache,c):
    with np.load(cache/(c+".npz"),allow_pickle=False) as f:
        y,E,p,r,t = [f[k] for k in ("y","E","profile","Re","t")]
    return predict(float(t),y,E,p,LENGTHS,float(r))


def reduce_lines(stream, W, n, b, K=16):
    v = np.empty((n,K),complex)
    q = np.empty((n,len(W),K),complex)
    energies = np.zeros(len(W))
    for i,a in enumerate(stream):
        rows = slice(i*b,(i+1)*b)
        p = np.fft.rfft(a,axis=1,norm="forward")
        p[:,0] = 0.
        v[rows] = p[:,1:K+1]
        for j,w in enumerate(W):
            g = p.copy()
            g[:,1:] *= np.sqrt(w)
            u = np.fft.irfft(g,n=n,axis=1,norm="forward")
            sq = np.fft.rfft(u*u,axis=1,norm="forward")
            integrated = (2*np.sum(abs(g)**2)-np.sum(abs(g[:,-1])**2))
            assert abs(integrated - sq[:,0].real.sum()) < 1e-8
            energies[j] += integrated/n
            q[rows,j,:] = sq[:,1:K+1]
    assert (i+1)*b == n
    return v, q, energies


def main(raw,cache,parts):
    parts.mkdir(parents=True,exist_ok=True)
    standard = read(BASE/"pipe-shell-g"/"modes.csv")
    for c,n in zip(ORDER,SIZES):
        W,B,_ = basis(cache,c)
        assert W.shape == (6,n//2)
        b = 128
        meta = {}
        v,q,H = reduce_lines(shell(raw,c,b,meta),W,n,b)
        prior = np.array([complex(float(x["u_real"]),float(x["u_imag"]))
                          for x in standard if x["case"] == c and x["m_z"]=="0"])
        e1 = max(abs(np.mean(v,axis=0)-prior))
        assert e1 < 1e-12
        e2 = 0.
        if c == "G":
            rows = [r for r in read(BASE/"pipe-ring-energy"/"modes.csv") if r["ring"]=="17"]
            ref = np.array([complex(float(r["q_re"]),float(r["q_im"])) for r in rows]).reshape(6,16)
            # The ring calculation used the actual radial position for the slopes.
            # Its main filters use the same documented Re, independent of height.
            e2 = np.max(abs(q[0]-ref))
            assert e2 < 1e-12
        np.savez(parts/(c+".npz"),v=v,q=q,H=H,err=[e1,e2])
        print(c,n,e1,e2,H,flush=True)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
