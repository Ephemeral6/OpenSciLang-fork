"""Conditional consistency of Gaia epoch velocities, not an orbit solution.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import math
from collections import defaultdict
from itertools import combinations, product
from statistics import correlation, median

from data import TIME_CUT, check, val, velocity, write

A = 648000000 / math.pi
K = 149597870.7 / 31557600
GM = 132712440018 / 149597870.7
BAD_RV = {1, 4, 5, 6, 9, 11, 13, 15}


def rounded(x):
    return "" if x is None else round(float(x), 7)


def outward(x):
    # Six-place ceiling with padding, cross-checked against the parent calculation.
    return math.ceil(1e6 * (x + 1e-8)) / 1e6


def envelope(row, width=8):
    """Rebuild the parent EDR3 necessary bound, including the wide-motion stress test."""
    values = lambda field: [val(row, field + str(i)) for i in (1, 2)]
    a, b = map(math.radians, values("ra"))
    d, g = map(math.radians, values("dec"))
    S = math.hypot(
        math.sin((g - d) / 2), math.sqrt(math.cos(d) * math.cos(g)) * math.sin((a - b) / 2)
    )
    mass, inv, tang, eps, proj = 0.0, 0.0, 0.0, 0.0, []
    tau = 6 / K
    for i in ("1", "2"):
        v = lambda k, i=i: val(row, k + i)
        p, e = v("parallax"), width * v("parallax_error")
        mag = (
            v("phot_g_mean_mag")
            + 5 * math.log10((p - e) / 100)
            - 2.5 * math.log10(1 + width / v("phot_g_mean_flux_over_error"))
        )
        check(6 < mag < 13.5 and p > e, "mass calibration")
        mass += 10 ** (
            3.129 + mag * (-1.5406 + mag * (0.27513 + mag * (-0.021661 + 0.0005991 * mag)))
        )
        inv += 1 / (p + e)
        tang += (
            K
            * (
                math.hypot(v("pmra"), v("pmdec"))
                + width * math.hypot(v("pmra_error"), v("pmdec_error"))
            )
            / (p - e)
        )
        if width == 8:
            eps += 4 * (v("ra_error") / math.cos(math.radians(v("dec"))) + v("dec_error")) / A
        dist = A / (p + e) - tau * 1000
        check(dist > 0, "distance")
        proj.append(tau * 1e6 / dist)
    lower = A * (S - eps) * inv
    w = GM * mass * (2 if width == 8 else 1.1)
    rmin = lower - tau * math.sqrt(4 * w / lower)
    check(0 < S - eps < 1 and rmin > lower / 2, "first crossing")
    bound = (math.sqrt(2 * w / lower) + (S + eps) * tang) / math.sqrt(1 - (S + eps) ** 2)
    accel = tau * w / rmin**2
    return bound, accel + sum(proj), [accel + x for x in proj]


def valid(r):
    good = r["rv_validity_flag"] == "true"
    check(
        r["rv_validity_flag"] in ("true", "false") and good == (int(r["rv_invalid_reason"]) == 0),
        "validity flag",
    )
    if good:
        check(velocity(r) is not None, "missing valid velocity")
    return good


def tag(r):
    t = int(r["transit_id"])
    return (1 + ((t >> 15) & 3), (t >> 12) & 7, 204800 * ((t >> 17) & 0x3FFFFFFFFFF))


def match(a, b):
    out = []
    for x, y in product(a, b):
        p, q = tag(x), tag(y)
        if p[:2] == q[:2] and abs(p[2] - q[2]) <= 2000000000:
            out.append((x, y))
    for i in (0, 1):
        check(len({r[i]["transit_id"] for r in out}) == len(out), "ambiguous match")
    return out


def offset(orbit, day):
    """SB1 v(t) minus gamma. Solve Kepler's equation by monotone bisection."""
    p, e, t, w, amp = [
        val(orbit, k)
        for k in (
            "period",
            "eccentricity",
            "t_periastron",
            "arg_periastron",
            "semi_amplitude_primary",
        )
    ]
    check(0 <= e < 1 and p > 0 and amp > 0, "elliptic SB1")
    w = math.radians(w)
    mean = math.tau * math.remainder((day - 2739.375 - t) / p, 1.0)
    lo, hi = -math.pi, math.pi
    for _ in range(58):
        E = (lo + hi) / 2
        if E - e * math.sin(E) < mean:
            lo = E
        else:
            hi = E
    check(abs(E - e * math.sin(E) - mean) < 1e-12, "Kepler residual")
    return (
        amp
        * (
            (1 - e**2) * math.cos(E) * math.cos(w)
            - math.sqrt(1 - e**2) * math.sin(E) * math.sin(w)
        )
        / (1 - e * math.cos(E))
    )


def interval_test(obs, k, pad, cap=None):
    """obs = [(centre, coefficient of k)], cap restricts the common point."""
    if not obs:
        return None, None, None
    intervals = [(x - k * s - pad, x + k * s + pad) for x, s in obs]
    if cap is not None:
        intervals = [(max(x, -cap), min(y, cap)) for x, y in intervals]
    # Closed endpoints: start events precede end events at the same coordinate.
    events = [(v, step) for l, h in intervals if l <= h for v, step in ((l, 1), (h, -1))]
    active = best = 0
    for _, step in sorted(events, key=lambda e: (e[0], -e[1])):
        active += step
        best = max(active, best)
    return len(obs) - best, max(l for l, _ in intervals), min(h for _, h in intervals)


def drops(obs, pad, cap=None):
    return tuple(interval_test(obs, k, pad, cap)[0] for k in (3, 5))


def critical(obs, pad, cap=None):
    """Smallest k>=0 allowing *all* closed intervals to meet."""
    if not obs:
        return None
    candidates = [0.0]
    for (a, e), (b, f) in combinations(obs, 2):
        candidates.append((abs(a - b) - 2 * pad) / (e + f))
    if cap is not None:
        candidates.extend((abs(a) - pad - cap) / e for a, e in obs)
    k = max(candidates)
    check(interval_test(obs, k + 1e-7, pad, cap)[0] == 0, "upper endpoint")
    if k > 1e-7:
        check(interval_test(obs, k - 1e-7, pad, cap)[0] > 0, "lower endpoint")
    return k


def scale_interval(points, k, pad, cap):
    """Eliminate the common difference from affine intervals in alpha."""
    bands = [(x, u, k * s + pad) for x, s, u in points]
    if cap is not None:
        bands.append((0.0, 0.0, cap))
    low, high = -math.inf, math.inf
    for (x, u, h), (y, v, g) in product(bands, repeat=2):
        # x + u alpha - h <= y + v alpha + g
        if u < v:
            low = max(low, (y - x + h + g) / (u - v))
        elif u > v:
            high = min(high, (y - x + h + g) / (u - v))
        elif x - y > h + g:
            return None
    return (low, high) if low <= high else None


def component(epochs, j, side, focus, drift):
    good = [x for x in epochs if valid(x)]
    screened = [x for x in good if int(x["outlier_status"]) not in BAD_RV]
    obs = [velocity(x) for x in good]
    reasons = [int(x["rv_invalid_reason"]) for x in epochs]
    d3, d5 = drops(obs, 0.5 + drift)
    q3, q5 = drops([velocity(x) for x in screened], 0.5 + drift)
    b5 = (
        max(
            [0.0]
            + [(abs(x - y) - 5 * (s + t)) / 2 - drift for (x, s), (y, t) in combinations(obs, 2)]
        )
        if obs
        else None
    )
    return dict(
        row1=j,
        star=side,
        flagged=int(side == focus),
        records=len(epochs),
        valid=len(good),
        bit9=sum(bool(r & 512) for r in reasons),
        bit11=sum(bool(r & 2048) for r in reasons),
        Ji=drift,
        drop3=d3,
        drop5=d5,
        kmin=rounded(critical(obs, 0.5 + drift)),
        bmin5=rounded(b5),
        kept=len(screened),
        kept_drop3=q3,
        kept_drop5=q5,
    )


def difference(x, y):
    u, a = velocity(x)
    v, b = velocity(y)
    return v - u, a + b


def catalogue(sel, t, j, narrow):
    keys = [sel.keys[j, i] for i in (1, 2)]
    old = [velocity(t["old"][u]) for u in keys]
    new = [velocity(t["single"][u], "radial_velocity_single") for u in keys]
    main = [velocity(t["main"][u]) for u in keys]

    def contrast(pair):
        return pair[1][0] - pair[0][0], 3 * (pair[0][1] + pair[1][1]) + 1

    y, h = contrast(new)
    z, g = contrast(main)
    row = sel.limits[j]
    for key, x in [
        ("Dmax", narrow),
        ("delta4single", y),
        ("half4single", h),
        ("delta4", z),
        ("half4", g),
    ]:
        check(abs(x - val(row, key)) < 1e-6, "DR4 comparison")
    x = b = slack3 = slack5 = None
    if all(old):
        x, b = contrast(old)
        prev = sel.previous[j]
        check(
            abs(x - val(prev, "delta3")) < 1e-6 and abs(b - val(prev, "half3")) < 1e-6,
            "DR3 comparison",
        )
        slack3, slack5 = [
            abs(x - y) - k * ((b + h - 2) / 3) - 2 - val(prev, "motion") for k in (3, 5)
        ]
        flag = [
            i
            for i, ((a, e), (c, f)) in enumerate(zip(old, new), 1)
            if abs(a - c) > 3 * (e + f) + 1
        ]
        check((slack3 > 0) == (j in sel.cases), "conflict")
        if j in sel.cases:
            check(flag == [sel.cases[j]], "affected side")
    else:
        check(j == 1580247 and not old[1], "missing DR3")
    return dict(
        row1=j,
        side=sel.cases.get(j),
        c3=rounded(x),
        H3=rounded(b),
        c4s=rounded(y),
        H4s=rounded(h),
        c4main=rounded(z),
        H4main=rounded(g),
        D0=rounded(narrow),
        slack3=rounded(slack3),
        slack5=rounded(slack5),
    )


def sb1(j, orbit, raw, drift, matched, D, J):
    gam = val(orbit, "center_of_mass_velocity")
    data = [r for r in raw if valid(r)]
    obs = [velocity(r) for r in data]
    predicted = [offset(orbit, val(r, "obs_time_rv")) for r in data]
    rest = [(v - u, e) for (v, e), u in zip(obs, predicted)]
    errors = [abs(v - gam) for v, _ in rest]
    within = lambda k: sum(d <= k * s + 0.5 for d, (_, s) in zip(errors, rest))
    d3, d5 = drops(rest, 0.5 + drift)
    paired = {x["transit_id"] for x, _ in matched}
    misses = [r for r, d, (_, s) in zip(data, errors, rest) if d > 3 * s + 0.5]
    worst = data[errors.index(max(errors))]
    worst_diff = worst_width = None
    for x, y in matched:
        if x["transit_id"] == worst["transit_id"]:
            d, width = difference(x, y)
            worst_diff = d + offset(orbit, val(x, "obs_time_rv"))
            worst_width = 3 * width + 1 + J
    stats = dict(
        row1=j,
        valid=len(obs),
        count_minus_orbit=len(obs) - int(orbit["rv_n_obs_primary"]),
        count_minus_good=len(obs) - int(orbit["rv_n_good_obs_primary"]),
        corr=rounded(correlation([x for x, _ in obs], predicted)),
        med_abs=rounded(median(errors)),
        max_abs=rounded(max(errors)),
        within3=within(3),
        within5=within(5),
        worst_half3=rounded(3 * velocity(worst)[1] + 0.5 + drift),
        worst_pair_d=rounded(worst_diff),
        worst_pair_half3=rounded(worst_width),
        miss3_paired=sum(r["transit_id"] in paired for r in misses),
        prediction_minus_gamma=rounded(median(predicted)),
        measured_minus_gamma=rounded(median(x - gam for x, _ in obs)),
        drop3_rest=d3,
        drop5_rest=d5,
        kmin_rest=rounded(critical(rest, 0.5 + drift)),
    )
    if not matched:
        return stats, []
    points = [(*difference(x, y), offset(orbit, val(x, "obs_time_rv"))) for x, y in matched]
    result = []
    for k in (3, 5):
        region = scale_interval(points, k, 1 + J, D)
        check(region and region[0] > 0 and region[0] < 1 < region[1], "scale interval")
        free = scale_interval(points, k, 1 + J, None)
        leave = [
            scale_interval(points[:i] + points[i + 1 :], k, 1 + J, D) for i in range(len(points))
        ]
        for alpha in (-1, 0, 1):
            corrected = [(x + alpha * u, s) for x, s, u in points]
            n, lo, hi = interval_test(corrected, k, 1 + J, D)
            result.append(
                dict(
                    row1=j,
                    k=k,
                    alpha=alpha,
                    matched=len(matched),
                    drop=n,
                    low=rounded(lo if n == 0 else None),
                    high=rounded(hi if n == 0 else None),
                    kmin=rounded(critical(corrected, 1 + J, D)),
                    alpha_low=rounded(region[0]),
                    alpha_high=rounded(region[1]),
                    no_gate_low=rounded(free[0]),
                    no_gate_high=rounded(free[1]),
                    omit_low=rounded(min(x for x, _ in leave)),
                    omit_high=rounded(max(x for _, x in leave)),
                )
            )
    return stats, result


def run(sel, t, out):
    by_id = defaultdict(list)
    for (uid, _), rec in sorted(t["epoch"].items()):
        by_id[uid].append(rec)
    stars, pairs, contrasts, orbits, scales = [], [], [], [], []
    for j in sorted(sel.stars):
        narrow = envelope(sel.stars[j], 5)[0]
        wide, motion, each = envelope(sel.stars[j])
        r = sel.limits[j]
        check(
            abs(wide - val(r, "wide_max")) < 1e-6
            and abs(motion - val(r, "orbital") - val(r, "perspective")) < 1e-7,
            "motion bounds",
        )
        D, J = outward(wide), outward(motion)
        contrasts.append(catalogue(sel, t, j, narrow))
        raw = [by_id[sel.keys[j, i]] for i in (1, 2)]
        check(all(raw), "missing product")
        common = match(*raw)
        good = [(x, y) for x, y in common if valid(x) and valid(y)]
        for i, rows in enumerate(raw, 1):
            drift = outward(each[i - 1])
            s = component(rows, j, i, sel.cases.get(j), drift)
            matched = [velocity(pair[i - 1]) for pair in good]
            s.update(matched_kmin=rounded(critical(matched, 0.5 + drift)))
            stars.append(s)
        obs = [difference(x, y) for x, y in good]
        d3, d5 = drops(obs, 1 + J, D)
        kept = [
            difference(x, y)
            for x, y in good
            if all(int(r["outlier_status"]) not in BAD_RV for r in (x, y))
        ]
        c3, c5 = drops(kept, 1 + J, D)
        delay = [abs(tag(x)[2] - tag(y)[2]) / 1e9 for x, y in common]
        pairs.append(
            dict(
                row1=j,
                common=len(common),
                matched=len(obs),
                early=sum(val(x, "obs_time_rv") < TIME_CUT for x, _ in good),
                max_dt_s=rounded(max(delay)),
                D=D,
                J=J,
                median=rounded(median(x for x, _ in obs) if obs else None),
                gate3=d3,
                gate5=d5,
                kmin=rounded(critical(obs, 1 + J, D)),
                kept=len(kept),
                kept_gate3=c3,
                kept_gate5=c5,
                high3=sum(x - 3 * s - 1 - J > D for x, s in obs),
                low3=sum(x + 3 * s + 1 + J < -D for x, s in obs),
            )
        )
        if j in sel.flips:
            orb, scan = sb1(j, t["orbit"][sel.keys[j, 1]], raw[0], outward(each[0]), good, D, J)
            orbits.append(orb)
            scales.extend(scan)
    for name, rows in [
        ("stars", stars),
        ("pairs", pairs),
        ("contrasts", contrasts),
        ("orbits", orbits),
        ("scales", scales),
    ]:
        write(out / (name + ".csv"), rows)
