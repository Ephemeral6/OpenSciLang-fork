"""Independent arithmetic and spectral checks on each saved velocity slab."""
import csv
from pathlib import Path
import sys

import numpy as np

import surfaces as S
from moments import profile, save


def powers(v, axis, first):
    """Real Fourier power of all lines, including the Nyquist bin."""
    x = v if axis==1 else v.T
    n = x.shape[1]
    assert n % 2 == 0
    # Chunk by full spatial lines, with no binning in wave number.
    P = np.zeros(n//2+1)
    for i in range(0,len(x),128):
        y = np.fft.rfft(x[i:i+128],axis=1)/n
        P += np.sum(y.real**2+y.imag**2,axis=0)
    P[1:-1] *= 2
    P /= len(x)
    return P.sum(), P[first:].sum(), P[0]


def control():
    v = np.cos(np.arange(24)*2*np.pi*8/24)[None,:]
    P, high, const = powers(v,1,8)
    assert abs(P-0.5)<1.e-12 and abs(high-0.5)<1.e-12 and const<1.e-24


def check(root, zen, out, cases):
    control()
    with (out/"moments.csv").open(encoding="utf8") as f:
        table = {(int(v["Reb"]),v["group"]):v for v in csv.DictReader(f)}
    rows = []
    for re in cases:
        p,m,T,win,j = profile(zen,re)
        h,t,n = S.GRID[re]
        for i in S.indices(root,re):
            name = S.fname(i)
            group = table[re,name]
            paths = [root/str(re)/name[:-3]/f"{key}_{j}.f32" for key in S.COMP]
            f = [np.memmap(b,dtype="<f4",mode="r",shape=(t,n)) for b in paths]
            lines = []
            for k, key in enumerate(("rr","tt","zz")):
                z = f[k][:-1].astype(float)
                z *= re/T
                z -= z.mean(axis=1).mean()
                var = float(group[key])
                for axis, start in [(0,(t-1)//3),(1,n//3)]:
                    power,high,zero = powers(z,axis,start)
                    rows.append(dict(Reb=re,file=name,component=key,
                                     direction=("theta","z")[axis],stop_exclusive=start,
                                     parseval_abs=abs(power-var),tail_share=high/var,zero=zero))
                    assert abs(power-var)<1e-10 and high < 1e-10*var
                del z
            # Independent raw sums, without in-place centering or a BLAS product.
            for k in range(0,t-1,64):
                block = np.stack([data[k:k+64,:].astype(float) for data in f])
                assert block.shape[1]==64 and k+64<t
                block *= re/T
                a,b,c=block
                lines.append([x.mean() for x in [a,b,c,a*a,b*b,c*c,a*b,a*c,b*c]])
            raw = np.mean(lines,axis=0)
            a,b,c=raw[:3]
            raw[3:] -= np.array([a*a,b*b,c*c,a*b,a*c,b*c])
            target=np.array([float(group[k]) for k in "ur ut uz rr tt zz rt rz tz".split()])
            diff=max(abs(raw-target))
            assert diff < 1e-10
            for line in rows[-6:]:
                line["max_moment_difference"] = diff
            print(re,i,f"{diff:.3g}",flush=True)
    save(out,"validation",rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    check(*map(Path,sys.argv[1:4]),list(map(int,sys.argv[4:])) or sorted(S.SIZE))
