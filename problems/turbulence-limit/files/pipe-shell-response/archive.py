"""Read mean profiles and a local radial stencil of the azimuthal spectral maps."""
import csv
import gzip
import hashlib
from itertools import islice
from pathlib import Path
import re
import sys
import numpy as np

HERE = Path(__file__).resolve().parent.parent
SHELL = HERE/"pipe-shell-g"
SPLIT = HERE/"pipe-shell-bands"
CASES = "BCDEFG"


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def save(path, a):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(a[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(a)


def check(path, h):
    with path.open("rb") as f:
        obj = hashlib.sha256()
        for b in iter(lambda: f.read(1<<20), b""):
            obj.update(b)
    assert obj.hexdigest() == h


def near_shell(file):
    with gzip.open(file, "rb") as f:
        assert f.readline().lower().replace(b" ",b"").strip() == b"variables=lz+,y+,w,v,u,t,p"
        m,n = map(int, re.findall(rb"\d+", f.readline()))
        p = np.arange(1, m+1)
        coord, energy = [], []
        for j in range(n):
            rows = list(islice(f,m))
            assert len(rows) == m
            y = float(rows[0].split()[1])
            if 1 < y < 25:
                z = np.fromstring(b"".join(rows), sep=" ").reshape(m,7)
                assert np.all(z[:,1] == y)
                assert np.all(z[:,4]>=0) and np.isfinite(z).all()
                coord.append(y)
                energy.append(z[:,4]/p)
        assert not f.read().strip()
    return np.array(coord[::-1]), np.array(energy[::-1])


def main(dns, maps, cache):
    cache.mkdir(exist_ok=True,parents=True)
    runs = {r["case"]: r for r in read(SHELL/"runs.csv")}
    records = read(SHELL/"reference.csv")
    for ref in records:
        c = ref["case"]
        r = runs[c]
        pr, sp = dns/ref["profile"], maps/ref["map"]
        check(pr,ref["profile_sha256"])
        check(sp,ref["map_sha256"])
        a = np.loadtxt(pr, comments="%")
        y, E = near_shell(sp)
        t = float(r["yplus"])
        i = np.argmin(abs(y-t))
        j = np.argmin(abs(a[:,0]-t))
        assert 2 <= i < len(y)-2 and 2 <= j < len(a)-2
        assert np.all(np.diff(y)>0) and np.all(np.diff(a[:,0])>0)
        assert E.shape[1] == int(r["n"])//2 and max(abs(y[i]-t),abs(a[j,0]-t)) < .03
        # Check the independently interpolated spectrum against the preceding analysis.
        em = np.array([np.interp(t,y,v) for v in E[:,:16].T])
        old = [float(k["reference"]) for k in read(SHELL/"harmonics.csv") if k["case"]==c]
        assert np.max(abs(em-old)) < 1e-12
        np.savez(cache/(c+".npz"), y=y, E=E, profile=a[:,[0,1,3]], t=t,
                 Re=float(r["re_tau"]), radius=float(r["radius"]))
        print(c, t, y[i], a[j,0], E.shape, flush=True)


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
