"""Compare two spectral marginals of Yao & Hussain (Zenodo 22769112).
Read numeric arrays only. Run without -O: the assertions are data checks.
"""
import csv
import datetime
import hashlib
import io
import math
from pathlib import Path
import sys
import zipfile

import h5py
import numpy as np

from fetch_y import CASES, filename, verify

COMP = ("rr", "tt", "rz", "zz")
TABLE = (7.229, 7.587, 7.968, 8.522, 9.117)


def save(out, file, rows):
    with (out / (file + ".csv")).open("w", newline="", encoding="utf8") as fp:
        writer = csv.DictWriter(fp, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def source(raw, c, files):
    """Return data in wall-to-axis order, all modes including zero."""
    zfile = raw / filename(c)
    sha = verify(zfile, c)
    with zipfile.ZipFile(zfile) as archive:
        def get(name):
            entry = archive.getinfo(name)
            assert entry.file_size < 400_000_000
            buf = archive.read(name)
            files.append(dict(case=c, archive=zfile.name, zip_sha256=sha,
                              member=name, nbytes=len(buf),
                              stamp=datetime.datetime(*entry.date_time).isoformat(),
                              member_sha256=hashlib.sha256(buf).hexdigest()))
            return io.BytesIO(buf)

        p, m = (np.loadtxt(get(f"PIPE_Re{c}_{kind}.dat")) for kind in ("RMS", "MEAN"))
        with h5py.File(get(f"Pipe_Re{c}_energy_spectra.h5"), "r") as f:
            def scalar(key):
                return float(f[key][0, 0])
            n, t, h, re = (int(scalar(key)) for key in ("Nz", "Nt", "Nr", "Reb"))
            L, u = scalar("Lz"), scalar("u_tau")
            r = f["R"][:].ravel()[::-1]
            assert r.size == h and np.all(np.diff(r) < 0) and r[0] == 1 and r[-1] > 0
            assert np.array_equal(f["kt"][:].ravel(), np.arange(t))
            assert np.array_equal(f["kz"][:].ravel(), 0.2 * np.arange(n//2))
            assert abs(L - 10 * np.pi) < 1e-12
            assert p.shape == (h, 9) and m.shape == (h, 8)
            assert np.array_equal(p[:, :3], m[:, :3])
            assert max(abs(r-p[:, 0])) < 5.1e-8
            assert np.isfinite(p).all() and np.isfinite(m).all()
            moments = {}
            for comp in COMP:
                pair = []
                for suffix, count, dk in [("kt", t, 1.), ("kz", n//2, 0.2)]:
                    y = f["E" + comp + "_" + suffix][:, :][:, ::-1]
                    assert y.shape == (count, h) and np.isfinite(y).all()
                    if comp != "rz":
                        assert y.min() > -1.e-28
                    # One sum per radius. Also check two orders of summation.
                    val = y.sum(axis=0) * dk / u**2
                    batched = np.ascontiguousarray(y.T).sum(axis=1) * dk / u**2
                    pair.extend([val, y[0] * dk / u**2, batched])
                moments[comp] = pair
    return r, n, t, re, u, p, m, moments


def peak(y, v):
    """Grid maximum, then vertex of the local interpolating quadratic."""
    idx = np.flatnonzero((y >= 5.) & (y <= 40.))
    j = idx[np.argmax(v[idx])]
    assert idx[0] < j < idx[-1]
    a, b = y[j-1] - y[j], y[j+1] - y[j]
    left, right = (v[j-1] - v[j])/a, (v[j+1] - v[j])/b
    curvature = (right - left) / (b-a)
    slope = left - curvature*a
    vertex = -slope / (2*curvature)
    assert curvature < 0 and a <= vertex <= b
    return dict(index0=int(j), y_grid=y[j], grid=v[j],
                y_quad=y[j]+vertex, quad=v[j]+vertex*slope/2)


def integrate(r, speed):
    """Composite local polynomial integration of 2*r*speed, including r=0."""
    x, q = np.r_[0., r[::-1]], np.r_[0., (2*r*speed)[::-1]]
    i = np.arange(len(x)-1)
    stencils = np.clip(i-2, 0, len(x)-6)[:, None] + np.arange(6)
    h = np.diff(x)
    nodes = (x[stencils] - x[:-1, None]) / h[:, None]
    matrix = nodes[:, None, :] ** np.arange(6)[None, :, None]
    b = np.ones((len(i), 6, 1)) / np.arange(1, 7)[None, :, None]
    weights = np.linalg.solve(matrix, b)[:, :, 0]
    return np.sum(h*np.sum(weights*q[stencils], axis=1))


def invert(r, n, u, gap):
    """Sign from the shape of the spectrum alone, without MEAN or RMS."""
    assert gap[1:].min() > 0 and abs(gap[0]) < 1e-30
    amp = np.sqrt(np.maximum(gap, 0)*(n-1)/2) * u
    amp[0] = 0
    i, = np.flatnonzero((amp[1:-1] < amp[2:]) & (amp[1:-1] < amp[:-2])) + 1
    laminar = 1 - r*r
    options = []
    for last in (i-1, i):
        delta = np.where(np.arange(len(r)) <= last, amp, -amp)
        speed = laminar + delta
        slopes = np.diff(speed)/np.diff(1-r)
        kink = max(abs(np.diff(slopes[i-2:i+2])))
        options.append((kink, last, speed, delta))
    return sorted(options, key=lambda t: t[0])


def maxabs(x):
    return float(np.max(np.abs(x)))


def rmse(x):
    return float(np.sqrt(np.mean(x*x)))


def allowed(moments, k, gap):
    """Necessary conditions on the two zero-mode 2x2 covariance matrices."""
    def get(j, factor):
        rr, rz, zz = (factor*moments[t][j] for t in ("rr", "rz", "zz"))
        assert np.all(rr > 0)
        return zz - rz**2 / rr
    cap = np.minimum(get(1, 1.) - gap, get(4, k))
    assert cap[1:].min() > 0
    return cap


def controls():
    # Mock velocities have constant bulk speed and one interior crossing.
    r = np.linspace(1., 0.001, 73)
    delta = (1-r*r)*(r*r-1/3)
    u, n = 0.02, 1024
    gap = 2*(delta/u)**2/(n-1)
    best, bad = invert(r, n, u, gap)
    assert maxabs(best[3] - delta) < 1e-14 and maxabs(bad[3] - delta) > 1e-4
    assert abs(integrate(r, best[2]) - 0.5) < 1e-13
    test = np.array([4., 6., 8., 14., 16., 18., 23., 40., 42.])
    a = peak(test, 9-(test-15.25)**2)
    assert a["quad"] == 9 and a["y_quad"] == 15.25
    # Synthetic constraints on two zero modes. Common removal of 3 passes
    # the diagonal check but fails the determinant check on the first.
    mock = {q: [None, np.full(3, v), None, None, np.full(3, w), None]
            for q, v, w in (("rr", 2., 1.), ("rz", -2., 1.), ("zz", 5., 5.))}
    cap = allowed(mock, 1., 1.)
    assert np.all(cap == 2.) and 5-1-3 > 0 and 2*(5-1-3)-4 < 0


def run(raw, out):
    sources, norm, profiles, checks, peaks = [], [], [], [], []
    for c, published in zip(CASES, TABLE):
        r, n, t, re, u, p, m, moments = source(raw, c, sources)
        T = np.median(p[1:, 2] / p[1:, 1])
        y, measured = p[:, 2], p[:, 5]
        win = (5 <= y) & (y <= 40)
        k = (10 / np.pi**2)*n/(n-1)
        for comp in COMP:
            a, a0, a2, b, b0, b2 = moments[comp]
            norm.append(dict(case=c, comp=comp, k=k, max_abs_raw=maxabs(a-b),
                             max_abs_asymptotic=maxabs(a-(10/np.pi**2)*b),
                             max_abs=maxabs(a-k*b), no_zero=maxabs(a-a0-k*(b-b0)),
                             max_abs_batched=maxabs(a2-k*b2),
                             max_order_variation=maxabs(a-a2-k*(b-b2))))
        a, a0, a2, b, b0, b2 = moments["zz"]
        z = k*b
        gap = a-z
        lam = 1-r*r
        # Independent forward comparison at original profile scale.
        M = m[:, 5] * T/re
        predicted = 2*((M-lam)/u)**2/(n-1)
        (kink, last, U, delta), (other, _, alt, _) = invert(r, n, u, gap)
        cap = allowed(moments, k, gap)
        lo = z-cap
        i = 1
        wall = re*u**2*(1-r[i])
        guess_n = lam[i]+delta[i]*np.sqrt(n/(n-1))
        r0 = moments["rz"][0]
        # Sensitivity check from local momentum balance at nonuniform spacing.
        def shear(width):
            g = np.zeros(len(r))
            for j in np.flatnonzero(win):
                idx = j + np.arange(-width, width+1)
                x = r[j]-r[idx]
                scale = maxabs(x)
                weights = np.linalg.solve(np.vander(x/scale, increasing=True), U[idx])
                g[j] = r[j] - weights[1]/scale/(re*u*u) - r0[j]
            return g[win]
        s, t5 = shear(3), shear(2)
        checks.append(dict(case=c, ReTau_table=CASES[c], peak_table3=published,
                           Re_b=re, Nr=len(r), Nz=n, Nt=t, u_spectrum=u,
                           T_spectrum=u*re, T_profile=T, radius_max=maxabs(r-p[:, 0]),
                           window=int(win.sum()), last_positive0=int(last),
                           kink=kink, kink_alt=other, flux=integrate(r, U),
                           flux_alt=integrate(r, alt), wall_signed=U[i]-wall,
                           wall_n=guess_n-wall, gap_min_inner=gap[1:].min(),
                           gap_max=gap.max(), gap_error=maxabs(predicted-gap),
                           gap_error_near=maxabs((predicted-gap)[win]),
                           rms_error_Uplus=rmse(U/u-m[:, 5]),
                           max_error_Uplus=maxabs(U/u-m[:, 5]),
                           max_error_Uplus_alt=maxabs(alt/u-m[:, 5]),
                           max_error_Uplus_n=maxabs((lam+delta*np.sqrt(n/(n-1)))/u-m[:, 5]),
                           max_error_velocity=maxabs(U-M),
                           max_shear7=maxabs(s), max_shear5=maxabs(t5),
                           max_shear_delta=maxabs(s-t5),
                           min_cap_inside=cap[1:].min(),
                           n_below=int(((measured < lo) & win).sum()),
                           n_above=int(((measured > z) & win).sum())))
        curves = dict(profile=measured, theta=a, axial=b, axial_scaled=z,
                      theta_pred=a-predicted, lower=lo, theta_n0=a-a0,
                      axial_n0=b-b0, axial_n0_scaled=k*(b-b0))
        for name, v in curves.items():
            item = peak(y, v)
            peaks.append(dict(case=c, method=name, **item,
                              mean_abs_window=float(np.mean(abs((v-measured)[win]))),
                              max_abs_window=maxabs((v-measured)[win])))
        for j in range(len(r)):
            profiles.append(dict(case=c, index0=j, r=r[j], yplus=y[j],
                                 A=a[j], A0=a0[j], Z=z[j], Z0=k*b0[j], D=gap[j],
                                 D_pred=predicted[j], U_profile=M[j], U_inferred=U[j],
                                 U_wrong=alt[j], variance=measured[j], lower=lo[j]))
        print(c, len(r), int(win.sum()), f"{U[i]-wall:.3g}", flush=True)
    for key, table in (("sources", sources), ("normalization", norm), ("profiles", profiles),
                       ("checks", checks), ("peaks", peaks)):
        save(out, key, table)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertion checks")
    controls()
    target = Path(sys.argv[2])
    target.mkdir(exist_ok=True, parents=True)
    run(Path(sys.argv[1]), target)
