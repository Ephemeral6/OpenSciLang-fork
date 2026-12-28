"""Validate the higher vertical resolution trace of C in Figure 11(c)."""
from pathlib import Path
import hashlib
import sys

import numpy as np

from calibrate import XLOG, grid, inputs, minimax, write
from peaks import inverse, ordinate_bounds, peak, shape


def compare(prior, dns, scratch, out):
    marks, _, _, _, scale = inputs(prior, dns, scratch)
    import csv
    with (prior/"sources.csv").open() as fp:
        provenance = {r["file"]: r["sha256"] for r in csv.DictReader(fp)}
    def data(name):
        buf = (dns/name).read_bytes()
        assert hashlib.sha256(buf).hexdigest() == provenance[name]
        return np.array([[float(x) if x != "-" else np.nan for x in line.split()]
                         for line in buf.decode().splitlines()
                         if line.strip() and line.lstrip()[0] not in "#%"])
    with np.load(scratch/"eleven.npz") as z:
        v = {k: z[k] for k in z.files}
    ty = np.arange(0., 9., 2.)
    tx = XLOG[:28]
    assert np.max(abs(v["xt"]-381.5-2214.5*tx/np.log10(1150))) <= .25
    assert np.max(abs(v["yt"]-329-1328.5*ty/8)) <= .25
    summary = data("stat_2025/flowprop_2025.dat")
    rows, fits, tests = [], [], []
    for ind, k in enumerate(["C", "C-FY", "C-L", "C-LL"]):
        name = ("stat_new/Pipe_profiles_Retau1140.dat" if k == "C" else
                f"stat_2025/Retau1140_{k[2:]}/Pipe_profile_Retau1140_{k[2:]}.dat")
        p = data(name)
        R, H, P = summary[ind+1, [1, 5, 6]]
        frac = grid(len(p)+1)
        frac = frac[frac*R >= 1]
        # Exclude the clipping intersection at 1. The remaining final
        # vertex corresponds to the cell not in the public profile.
        X, Y = v[k][1:].T
        p = p[p[:, 0] >= 1]
        assert len(frac) == len(X) == len(p)+1
        nodes = R*frac
        dx = X-381.5-2214.5*np.log10(nodes)/np.log10(1150)
        dy = Y[:-1]-329-1328.5*p[:, 3]/8
        assert max(abs(dx)) < .25
        i = np.argmax(Y)
        assert i == np.argmax(p[:, 3])
        sel = slice(i-1, i+2)
        x, y = nodes[sel], Y[sel]
        h, pt = peak(p[:, 0], p[:, 3])
        rows.append(dict(case=k, edition_max=v["journal_error"][ind], table_R=R,
                         profile_R=scale[k], total=len(X), paired=len(p), dx=max(abs(dx)),
                         dy=max(abs(dy)), outside=sum(abs(dy) > .25)))
        for tag, xx, target, center in [("summary", x, H, P), ("profile", p[sel, 0], h, pt)]:
            assert xx[0] < center < xx[-1]
            M = np.c_[np.ones(8), np.r_[ty, [target]*3], np.r_[np.zeros(5), -(xx-center)**2]]
            err, sol, _ = minimax(M, np.r_[v["yt"], y])
            fits.append(dict(case=k, model=tag, minimax=err, offset=sol[0], slope=sol[1], curvature=sol[2]))
        for tol in (.25, .30, .50):
            alpha_lo, alpha_hi = np.log(10.)*np.array(inverse(v["xt"], tx, tol, [1., 0.]))
            dl, dr = np.diff(X[sel])
            r1 = -np.expm1(-alpha_lo*(dl-2*tol))/np.expm1(alpha_hi*(dr+2*tol))
            r2 = -np.expm1(-alpha_hi*(dl+2*tol))/np.expm1(alpha_lo*(dr-2*tol))
            A, B = ordinate_bounds(y, tol, r1, r2)
            low, high = (inverse(v["yt"], ty, tol, [A, 1])[0],
                         inverse(v["yt"], ty, tol, [B, 1])[1])
            tests.append(dict(case=k, tol=tol, lower=low, upper=high, summary=H, profile=h))
        if k == "C":
            u = marks[k]
            delta = abs((u[:, 1]-329)*14-(Y-329)*8)/1328.5
            assert max(delta) <= .25*22/1328.5
            widths = []
            for t in (.25, .30, .50):
                lower = np.maximum((u[:, 1]-329-t)*14, (Y-329-t)*8)/1328.5
                upper = np.minimum((u[:, 1]-329+t)*14, (Y-329+t)*8)/1328.5
                assert np.all(lower < upper)
                s = (x[1]-x[0])/(x[2]-x[1])
                small = [upper[i-1], lower[i], lower[i+1]]
                large = [lower[i-1], upper[i], upper[i+1]]
                assert shape(s, small)[0] > 0
                low = shape(s, small)[1]
                high = shape(s, large)[1]
                ds = (x-P)**2
                min_k = max((H-upper[sel])/ds)
                max_k = min((H-lower[sel])/ds)
                assert 0 < min_k < max_k
                widths.append(dict(tol=t, n=len(lower), delta=max(delta), min_height=low,
                                   max_height=high, min_k=min_k, max_k=max_k))
            write(out/"intersection.csv", widths)
    write(out/"eleven.csv", rows)
    write(out/"eleven_fits.csv", fits)
    write(out/"eleven_heights.csv", tests)
    print(*rows, *fits[:2], *tests[:3], *widths[:1], sep="\n")


if __name__ == "__main__":
    compare(*map(Path, sys.argv[1:]))
