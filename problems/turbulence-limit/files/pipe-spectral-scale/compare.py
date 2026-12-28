"""Test common radial geometry, units and necessary variance inequalities."""
from pathlib import Path
import csv
import hashlib
import sys

import numpy as np

from maps import CODES
from reduce_maps import half, write


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def columns(rows, fields):
    return np.array([[float(r[k]) for k in fields.split()] for r in rows]).T


def reference(prior, dns, tag):
    short = tag.split("_")[0]
    code = CODES[tag]
    fn = (f"stat_2025/Retau{code}/Pipe_profile_Retau{code}.dat" if "_" in code
          else f"stat_new/Pipe_profiles_Retau{code}.dat")
    source = {r["file"]: r["sha256"] for r in read(prior/"sources.csv")}
    def numbers(name):
        content = (dns/name).read_bytes()
        assert hashlib.sha256(content).hexdigest() == source[name]
        return [v.split() for v in content.decode("utf8").splitlines()
                if v.strip() and v.lstrip()[0] not in "%#"]
    data = numbers(fn)
    summary = numbers("stat_2025/flowprop_2025.dat")
    order = ["B", "C", "C-FY", "C-L", "C-LL", "D", "E", "F", "G"]
    table = summary[order.index(short)]
    scale = next(r for r in read(prior/"scale.csv")
                 if r["family"] == "profile" and r["case"] == short)
    assert float(scale["Re_global"]) == float(table[1])
    return data, table, scale


def radial(n):
    j = np.arange(n+1, dtype=float)
    h = (.05*j+(.4*np.pi*j)**(4/3)*(j/40)**2)/(1+(j/40)**2)
    return (h[:-2]+h[1:-1])/(2*h[-1])


def peak(x, f):
    k = np.argmax(np.where((x >= 5) & (x <= 40), f, -np.inf))
    z = x[k-1:k+2]-x[k]
    a, b, c = np.linalg.solve(np.vander(z, 3), f[k-1:k+2])
    assert a < 0 and z[0] <= -b/(2*a) <= z[-1]
    return k, x[k]-b/(2*a), c-b*b/(4*a)


def geom(name, meta, y, p, table, scale):
    grid = radial(len(y)+1)
    h = half(y)
    L, H = max((y-h)/grid), min((y+h)/grid)
    l, u = float(meta["Re_low"]), float(meta["Re_high"])
    assert max(l, L) < min(u, H)
    a, b = float(scale["min_Re"]), float(scale["max_Re"])
    t = float(table[1])
    common = max(l, a, L) <= min(u, b, H)
    inside = max(l, L) <= t <= min(u, H)
    # Absolute discrepancy as a fraction of R in nominal coordinates.
    delta = np.max(abs(p[:, 0]/((a+b)/2)-grid))
    return dict(map=name, Re_table=t, Re_profile=(a+b)/2, Re_map=(l+u)/2,
                from_lambda_lo=l, from_lambda_hi=u, from_y_lo=L, from_y_hi=H,
                same_profile=int(common), same_table=int(inside), profile_grid_delta=delta)


def investigate(y, h, omitted, p, ref, win):
    # Test of the raw columns and two matching rules in physical wall units.
    # h is the resolved axial variance. The minimum below omits Nyquist
    # and reduces the entire remaining sum by 1e-7 (rounding sensitivity).
    Rp, Rm = ref["Re_profile"], ref["Re_map"]
    worst = (h-omitted)*(1-1e-7)
    align = np.interp(y/Rm, p[:, 0]/Rp, p[:, 3])
    for how, values in [("printed", p[:, 3]),
                        ("same_index", p[:, 3]*(Rp/Rm)**2),
                        ("same_radius", align*(Rp/Rm)**2)]:
        diff = values-h
        broad = values*(1+1e-7)-worst
        where = np.flatnonzero(win)
        im = where[np.argmin(diff[win])]
        yield dict(match=how, cells=len(y), negative=int(sum(diff < 0)),
                   window=int(sum(win)), window_negative=int(sum(diff[win] < 0)),
                   robust=int(sum(broad < 0)), robust_window=int(sum(broad[win] < 0)),
                   min_residual=min(diff), min_window=diff[im],
                   worst_index=im+1, y_worst=y[im], robust_min=min(broad[win]),
                   relative_excess=max((h[win]-values[win])/values[win]),
                   max_multiplier=min(values[win]/h[win]))


def main(prior, dns, out):
    maps = read(out/"maps.csv")
    values = read(out/"resolved.csv")
    assert [r["map"] for r in maps] == list(CODES)
    scales, tests, heights, nodes = [], [], [], []
    for meta in maps:
        tag = meta["map"]
        data, table, scale = reference(prior, dns, tag)
        p = np.array(data, dtype=float)
        d = [v for v in values if v["map"] == tag]
        y, h, ny, theta, pressure = columns(d, "y zz zz_nyquist tt pp")
        assert len(y) == len(p) == int(meta["levels"])
        ref = geom(tag, meta, y, p, table, scale)
        scales.append(ref)
        Rp, Rm, Rt = (ref[k] for k in ("Re_profile", "Re_map", "Re_table"))
        win = (y >= 5) & (y <= 40)
        assert np.array_equal(win, (p[:, 0] >= 5) & (p[:, 0] <= 40))
        assert np.array_equal(win, (y*Rt/Rm >= 5) & (y*Rt/Rm <= 40))
        for v in investigate(y, h, ny, p, ref, win):
            tests.append(dict(map=tag, **v))
            if v["match"] == "same_index":
                print(tag, ref["same_table"], ref["same_profile"],
                      v["robust"], v["robust_window"], v["window"], v["min_window"])
        # For any matched set of samples the total peak from a concave
        # three-point fit must dominate the resolved DISCRETE maximum.
        k, yp, vp = peak(y, h)
        _, xp, fp = peak(p[:, 0], p[:, 3])
        target = float(table[5])
        lower = np.max(((h-ny)*(Rm/Rt)**2)[win])*(1-1e-7)
        limit = float(table[5])*(1+1e-7)
        best_p = np.max(((h-ny)*(Rm/Rp)**2)[win])*(1-1e-7)
        heights.append(dict(map=tag, index=k+1, y=y[k], resolved=h[k], nyquist=ny[k],
                            y_fit=yp, resolved_fit=vp, profile_fit=fp, y_profile=xp,
                            table_fit=target, discrete_in_table=h[k]*(Rm/Rt)**2,
                            table_margin=target-h[k]*(Rm/Rt)**2,
                            safe_table_margin=limit-lower,
                            safe_profile_margin=fp*(1+1e-7)-best_p))
        for i in np.flatnonzero(win):
            g = Rp/Rm
            nodes.append(dict(map=tag, index=i+1, y=y[i], profile_in_map=p[i, 3]*g*g,
                              residual=p[i, 3]*g*g-h[i], theta_residual=p[i, 5]*g*g-theta[i],
                              pressure_residual=p[i, 7]*g**4-pressure[i],
                              robust_margin=p[i, 3]*g*g*(1+1e-7)-(h[i]-ny[i])*(1-1e-7)))
    write(out/"scales.csv", scales)
    write(out/"align.csv", tests)
    write(out/"peaks.csv", heights)
    write(out/"window.csv", nodes)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
