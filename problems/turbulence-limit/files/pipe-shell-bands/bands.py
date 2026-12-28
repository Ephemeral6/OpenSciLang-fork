"""Resolve each low mode of squared velocity into transverse energy terms."""
from pathlib import Path
import csv
import sys
import numpy as np

PRIOR = Path(__file__).resolve().parent.parent/"pipe-shell-g"
sys.path.insert(0, str(PRIOR))
from shell import shell, save
from fetch import ORDER, SIZES
from reverse import swap_stream


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def coefficients(stream, mean, n, width, K=16):
    # Rows are samples along the retained coordinate. Transform the other axis.
    phi = 2*np.pi*np.outer(np.arange(K+1), np.arange(n))/n
    basis = np.concatenate((np.cos(phi), -np.sin(phi)), axis=0)/n
    total = np.zeros((2*K+2, n//2+1), dtype="f8")
    u0 = np.empty(n)
    whole = np.empty(n)
    for i, x in enumerate(stream):
        a = slice(i*width, (i+1)*width)
        u = x-mean
        u0[a] = np.mean(u, axis=1)
        whole[a] = np.mean(u**2, axis=1)
        F = np.fft.rfft(u, axis=1, norm="forward")
        power = F.real**2+F.imag**2
        power[:,1:-1] *= 2
        total += basis[:,a] @ power
    assert (i+1)*width == n
    d = total[:K+1].T+1j*total[K+1:].T
    v = np.fft.rfft(u0, norm="forward")[1:K+1]
    q = np.fft.rfft(whole, norm="forward")[1:K+1]
    direct = np.fft.rfft(whole-u0**2, norm="forward")[1:K+1]
    assert np.max(abs(d[:,1:].sum(axis=0)-q)) < 1e-11
    assert np.max(abs(d[1:,1:].sum(axis=0)-direct)) < 1e-11
    assert abs(d[:,0].sum()-whole.mean()) < 1e-10
    assert max(abs(np.fft.rfft(u0**2, norm="forward")[1:K+1]-d[0,1:])) < 1e-11
    return d, v, q, direct


def main(source, work, parts):
    for d in (work, parts):
        d.mkdir(parents=True, exist_ok=True)
    standard = {r["case"]: r for r in read(PRIOR/"runs.csv")}
    modes = read(PRIOR/"modes.csv")
    for case, n in zip(ORDER,SIZES):
        ref = standard[case]
        for axis in ("z","theta"):
            checks = {}
            b = 128
            gen = shell(source, case, b, checks)
            if axis == "theta":
                gen = swap_stream(gen, n, b, work)
            d, v, q, direct = coefficients(gen, float(ref["mean"]), n, b)
            assert checks["sha256"] == ref["sha256"]
            x, y = ("m_z","n_theta") if axis == "z" else ("n_theta","m_z")
            r = [a for a in modes if a["case"] == case and int(a[y]) == 0]
            assert [int(a[x]) for a in r] == list(range(1,17))
            before = [np.array([complex(float(a[k+"_real"]),float(a[k+"_imag"])) for a in r])
                      for k in ("u","q")]
            err = [max(abs(v-before[0])), max(abs(q-before[1])),
                   max(abs(d[:,1:].sum(axis=0)-before[1])),
                   max(abs(d[1:,1:].sum(axis=0)-direct)),
                   abs(d[:,0].sum()-float(ref["variance"]))]
            assert max(err) < 1e-11
            print(case, axis, max(err), flush=True)
            np.savez(parts/(case+"_"+axis+".npz"), d=d, v=v, q=q, error=err)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
