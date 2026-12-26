"""Time-split tests for pair 888354. No frequencies chosen on velocities.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import math

import numpy as np
from data import PHOTO, TIME_CUT, check, val, velocity, write
from motion import match, valid


def usable(row, band):
    if int(row["transit_proc_flags"]) != 564 or (band == "g" and int(row["g_n_obs"]) < 6):
        return False
    x = [row[band + suffix] for suffix in ("_obs_time", "_mag", "_flux_error")]
    return all(a and math.isfinite(float(a)) for a in x) and float(x[2]) > 0


def light(records, band="g"):
    return np.array(
        sorted(
            (val(r, band + "_obs_time"), val(r, band + "_mag"))
            for r in records
            if usable(r, band)
        )
    ).T


def harmonics(t, f):
    x = 2 * np.pi * f * (t - TIME_CUT)
    return np.column_stack((np.cos(x), np.sin(x)))


def fit(t, y, f):
    a = np.column_stack((np.ones(t.size), harmonics(t, f)))
    u, _, rank, _ = np.linalg.lstsq(a, y, rcond=None)
    check(rank == 3, "rank deficient")
    return 1 - np.sum((y - a @ u) ** 2) / np.sum((y - y.mean()) ** 2), np.linalg.norm(u[1:]), u


def score(t, y, f):
    # Project away the intercept, orthogonalize sine against cosine for each f.
    z = (y - y.mean()) / np.linalg.norm(y - y.mean())
    out = np.empty(len(f))
    for i in range(0, len(f), 1024):
        a = 2 * np.pi * f[i : i + 1024, None] * (t - TIME_CUT)
        c, s = np.cos(a), np.sin(a)
        c -= c.mean(axis=1, keepdims=True)
        s -= s.mean(axis=1, keepdims=True)
        c /= np.linalg.norm(c, axis=1, keepdims=True)
        s -= c * np.sum(c * s, axis=1, keepdims=True)
        s /= np.linalg.norm(s, axis=1, keepdims=True)
        out[i : i + 1024] = (c @ z) ** 2 + (s @ z) ** 2
    check(np.isfinite(out).all(), "period scan")
    return out


def search(t, y):
    span = np.ptp(t)
    step = 1 / (12 * span)
    freq = np.arange(0.1, 10.0, step)
    power = score(t, y, freq)
    i = power.argmax()
    second = np.argmax(np.where(abs(freq - freq[i]) >= 2 / span, power, -1))
    grid = np.linspace(freq[i] - step, freq[i] + step, 2001)
    check(0.1 <= grid.min() and grid.max() < 10, "edge peak")
    fine = score(t, y, grid)
    f = grid[fine.argmax()]
    r, amp, u = fit(t, y, f)
    check(abs(r - fine.max()) < 1e-9, "direct fit")
    return (
        f,
        u,
        dict(
            n=len(t),
            span_d=round(span, 5),
            grid_n=len(freq),
            coarse_d=round(1 / freq[i], 10),
            coarse_R2=round(power[i], 7),
            runner_d=round(1 / freq[second], 10),
            runner_R2=round(power[second], 7),
            peak_d=round(1 / f, 10),
            R2=round(r, 7),
            semi_mag=round(amp, 7),
        ),
    )


def demean(t, y, f, gap):
    # Include a separate intercept for each run. Singletons cannot contribute.
    a = np.column_stack((harmonics(t, f), y))
    groups = np.split(a, np.where(np.diff(t) > gap)[0] + 1)
    multi = [v for v in groups if len(v) > 1]
    z = np.vstack([v - v.mean(axis=0) for v in multi])
    v, r = z[:, :2], z[:, 2]
    u = np.linalg.lstsq(v, r, rcond=None)[0]
    return dict(
        gap_d=gap,
        groups=len(groups),
        multiple=len(multi),
        informative=len(r),
        partial_R2=round(1 - np.sum((r - v @ u) ** 2) / (r @ r), 7),
        semi_mag=round(np.linalg.norm(u), 7),
    )


def extract(sel, t):
    first, second = [sel.keys[PHOTO, i] for i in (1, 2)]
    a, b = [[v for (s, _), v in t["photo"].items() if s == uid] for uid in (first, second)]
    times, y = light(b)
    shared = [
        (val(q, "g_obs_time"), val(q, "g_mag") - val(p, "g_mag"))
        for p, q in match(a, b)
        if usable(p, "g") and usable(q, "g")
    ]
    rv = [
        (val(v, "obs_time_rv"), velocity(v)[0])
        for (s, _), v in t["epoch"].items()
        if s == second and valid(v)
    ]
    samples = dict(
        G2=(times, y),
        BP2=light(b, "bp"),
        RP2=light(b, "rp"),
        G1=light(a),
        G2_nine=light([r for r in b if int(r["g_n_obs"]) == 9]),
        G2minus1=np.array(sorted(shared)).T,
        RV2=np.array(sorted(rv)).T,
    )
    return samples, (len(a), len(b)), t["rotation"][second]


def run(sel, t, out):
    samples, totals, rot = extract(sel, t)
    times, y = samples["G2"]
    early = times < TIME_CUT
    periods = {}
    scans = []
    for era, mask in [("full", np.ones(len(y), dtype=bool)), ("early", early), ("late", ~early)]:
        f, coef, rec = search(times[mask], y[mask])
        periods[era] = f
        other = ~mask
        transfer, refit = None, None
        if other.any():
            # Keep all coefficients and the frequency fixed. Baseline: training mean.
            v = coef[0] + harmonics(times[other], f) @ coef[1:]
            transfer = round(
                1 - np.sum((y[other] - v) ** 2) / np.sum((y[other] - y[mask].mean()) ** 2), 7
            )
            refit = round(fit(times[other], y[other], f)[0], 7)
        scans.append(
            dict(window=era, **rec, test_n=int(other.sum()), frozen_Q=transfer, refit_R2=refit)
        )
    p = val(rot, "best_rotation_period")
    seg = np.asarray([float(x) for x in rot["segments_rotation_period"].strip("()").split(",")])
    check(len(seg) == int(rot["num_segments"]) and np.all(seg > 0) and p > 0, "rotation table")
    periods.update(archive=1 / p, double_period=periods["full"] / 2)
    comparisons, runs = [], []
    for label, (x, z) in samples.items():
        for name, f in periods.items():
            r, amp, _ = fit(x, z, f)
            comparisons.append(
                dict(
                    series=label,
                    frequency_from=name,
                    n=len(z),
                    R2=round(r, 7),
                    semi_amplitude=round(amp, 7),
                )
            )
        if label in ("G1", "G2"):
            for gap in (0.5, 1.0, 2.0):
                runs.append(dict(series=label, **demean(x, z, periods["full"], gap)))
    anchor = [
        dict(
            row1=PHOTO,
            records1=totals[0],
            records2=totals[1],
            segments=len(seg),
            segment_min_d=round(seg.min(), 8),
            segment_max_d=round(seg.max(), 8),
            full_minus_archive_s=round((1 / periods["full"] - p) * 86400, 6),
            shift_cycles=round(np.ptp(times) * (1 / p - periods["full"]), 6),
            linear_error_cycles=round(
                np.ptp(times) * val(rot, "best_rotation_period_error") / p**2, 6
            ),
        )
    ]
    for name, rows in [
        ("scans", scans),
        ("period_tests", comparisons),
        ("runs", runs),
        ("anchor", anchor),
    ]:
        write(out / (name + ".csv"), rows)
