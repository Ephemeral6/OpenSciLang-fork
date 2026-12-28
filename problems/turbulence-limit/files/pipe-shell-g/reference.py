"""Compare the shell at its nominal height with archived profiles and spectra."""
import csv
import gzip
from itertools import islice
from pathlib import Path
import re
import sys

import numpy as np

from fetch import ORDER, NAMES, digest
from shell import save


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def spectrum(file, y):
    # Full map, although only the first 32 terms on the two adjacent layers are needed.
    with gzip.open(file, "rb") as f:
        assert f.readline().lower().replace(b" ", b"").strip() == b"variables=lz+,y+,w,v,u,t,p"
        modes, levels = map(int, re.findall(rb"\d+", f.readline()))
        prev, out = None, None
        for j in range(levels, 0, -1):
            rows = list(islice(f, modes))
            assert len(rows) == modes
            a = np.fromstring(b"".join(rows[:32]), sep=" ").reshape(32, 7)
            h = a[0, 1]
            assert np.all(a[:, 1] == h)
            energy = a[:, 4]/np.arange(1, 33)
            if prev is not None and h <= y < prev:
                w = (y-h)/(prev-h)
                out = j, h, prev, (1-w)*energy+w*upper
            prev, upper = h, energy
        assert out is not None
        return out


def main(dns, maps, parts, out):
    local = Path(__file__).resolve().parent.parent
    profiles = {r["file"]: r["sha256"] for r in read(local/"pipe-grid-check"/"sources.csv")}
    tables = {r["map"]: r for r in read(local/"pipe-spectral-scale"/"maps.csv")}
    base, share = [], []
    for i, case in enumerate(ORDER):
        r = read(parts/(case+"_run.csv"))[0]
        y = float(r["yplus"])
        pr = "stat_new/Pipe_profiles_"+NAMES[i].split("/")[0]+".dat"
        assert profiles[pr] == digest(dns/pr)
        p = np.loadtxt(dns/pr, comments="%")
        assert min(p[:, 0]) < y < max(p[:, 0])
        V, U = [np.interp(y, p[:, 0], p[:, k]) for k in (3, 1)]
        f = tables[case]
        assert digest(maps/f["path"]) == f["sha256"]
        j, lo, hi, spec = spectrum(maps/f["path"], y)
        s = np.array([float(row["energy"]) for row in read(parts/(case+"_theta.csv"))][1:])
        modes = read(parts/(case+"_modes.csv"))
        zero = {int(row["n_theta"]): 2*(float(row["u_real"])**2+float(row["u_imag"])**2)
                for row in modes if int(row["m_z"]) == 0}
        for t in range(1, 17):
            assert s[t-1] >= zero[t]
            share.append(dict(case=case, mode=t, zero_power=zero[t], energy=s[t-1],
                              fraction=zero[t]/s[t-1], reference=spec[t-1],
                              snap_ratio=s[t-1]/spec[t-1]))
        d = float(r["variance"])-V
        base.append(dict(case=case, yplus=y, U_profile=U, V_profile=V,
                         dU=float(r["mean"])-U, d=d, z0=d/np.sqrt(float(r["sumP2"])),
                         below=j, y_low=lo, y_high=hi, ratio_1_8=sum(s[:8])/sum(spec[:8]),
                         ratio_9_32=sum(s[8:])/sum(spec[8:]), profile=pr,
                         profile_sha256=profiles[pr], map=f["path"], map_sha256=f["sha256"]))
        print(case, d, share[-13]["fraction"], share[-13]["snap_ratio"], flush=True)
    save(out/"reference.csv", base)
    save(out/"harmonics.csv", share)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
