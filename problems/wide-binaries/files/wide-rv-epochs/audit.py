"""A second calculation on the private projections. Does not import the analysis.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import csv
import hashlib
import math
from pathlib import Path
from statistics import median

import numpy as np

HERE = Path(__file__).resolve().parent


def rows(p):
    with p.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def close(x, y, tol=1e-6):
    need(abs(float(x) - float(y)) < tol, (x, y))


def cross(a, b):
    # Split the transit number by integer division, compare in units of OBMT ticks.
    def key(t):
        u, _ = divmod(int(t["transit_id"]), 4096)
        v, ccd = divmod(u, 8)
        ticks, fov = divmod(v, 4)
        return (fov, ccd), ticks % 2**42

    used, matches = set(), []
    for r in a:
        fov, tick = key(r)
        cand = [q for q in b if key(q)[0] == fov and abs(key(q)[1] - tick) <= 9765]
        need(len(cand) <= 1, "ambiguous")
        if cand:
            q = cand[0]
            need(q["transit_id"] not in used and abs(key(q)[1] - tick) <= 1220, "0.25 s test")
            used.add(q["transit_id"])
            matches.append((r, q))
    return matches


def rv(r):
    return float(r["radial_velocity"]), float(r["radial_velocity_error"])


def loss(points, k, pad, cap=math.inf):
    if not points:
        return ""
    a = [(x - pad - k * s, x + pad + k * s) for x, s in points]
    ends = [max(-cap, x) for x, _ in a]
    best = max(sum(l <= x <= h and -cap <= x <= cap for l, h in a) for x in ends)
    return str(len(points) - best)


def min_k(points, pad, cap=math.inf):
    lo, hi = 0.0, 10000.0
    for _ in range(54):
        k = (lo + hi) / 2
        l = max(x - pad - k * s for x, s in points)
        h = min(x + pad + k * s for x, s in points)
        if max(-cap, l) <= min(cap, h):
            hi = k
        else:
            lo = k
    return hi


def curve(o, r):
    p, e, k, w, t = [
        float(o[x])
        for x in [
            "period",
            "eccentricity",
            "semi_amplitude_primary",
            "arg_periastron",
            "t_periastron",
        ]
    ]
    rel = float(r["obs_time_rv"]) - ((2017.5 - 2000) * 365.25 + 2451545 - 2455197.5)
    mean = ((rel - t) / p % 1.0) * 2 * math.pi
    x = mean
    for _ in range(12):
        x += (mean - x + e * math.sin(x)) / (1 - e * math.cos(x))
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(x / 2), math.sqrt(1 - e) * math.cos(x / 2))
    return k * (math.cos(nu + math.radians(w)) + e * math.cos(math.radians(w)))


def polygon(obs, k, pad, cap):
    # Clip a wide rectangle in (alpha, delta) by the individual strips.
    poly = [(-100.0, -cap), (100.0, -cap), (100.0, cap), (-100.0, cap)]
    for x, s, u in obs:
        for sign in (-1.0, 1.0):

            def distance(p, s=s, sign=sign, u=u, x=x):
                return k * s + pad - sign * (p[1] - x - p[0] * u)

            new = []
            for a, b in zip(poly, poly[1:] + poly[:1]):
                p, q = distance(a), distance(b)
                if p >= 0:
                    new.append(a)
                if (p >= 0) != (q >= 0):
                    new.append(tuple(m + (n - m) * p / (p - q) for m, n in zip(a, b)))
            poly = new
    need(poly and max(abs(a) for a, _ in poly) < 99, "clipping edges")
    return min(a for a, _ in poly), max(a for a, _ in poly)


def velocity_audit(source, out, ids, orbits):
    star = {(int(r["row1"]), int(r["star"])): r for r in rows(out / "stars.csv")}
    data = {uid: [] for uid in ids.values()}
    for r in source["epoch"]:
        data[r["source_id"]].append(r)
    for item in rows(out / "pairs.csv"):
        j = int(item["row1"])
        D, J = float(item["D"]), float(item["J"])
        a, b = [data[ids[j, i]] for i in (1, 2)]
        ok = lambda v: v["rv_invalid_reason"] == "0" and float(v["radial_velocity_error"]) > 0
        clean = lambda v: int(v["outlier_status"]) in {-1, 0, 2, 3, 7, 8, 10, 12, 14}
        for i, raw in enumerate((a, b), 1):
            r = star[j, i]
            v = [rv(z) for z in raw if ok(z)]
            w = [rv(z) for z in raw if ok(z) and clean(z)]
            pad = 0.5 + float(r["Ji"])
            need((len(v), len(w)) == (int(r["valid"]), int(r["kept"])), "per star")
            if v:
                close(min_k(v, pad), r["kmin"])
            for k in (3, 5):
                need(
                    loss(v, k, pad) == r["drop" + str(k)]
                    and loss(w, k, pad) == r["kept_drop" + str(k)],
                    "drop count",
                )
        common = cross(a, b)
        both = [(x, y) for x, y in common if ok(x) and ok(y)]
        need((len(common), len(both)) == (int(item["common"]), int(item["matched"])), "matching")
        diff = lambda x, y: (rv(y)[0] - rv(x)[0], rv(x)[1] + rv(y)[1])
        z = [diff(x, y) for x, y in both]
        if z:
            close(min_k(z, 1 + J, D), item["kmin"])
            close(median(x for x, _ in z), item["median"])
        for k in (3, 5):
            w = [diff(x, y) for x, y in both if clean(x) and clean(y)]
            need(
                loss(z, k, 1 + J, D) == item["gate" + str(k)]
                and loss(w, k, 1 + J, D) == item["kept_gate" + str(k)],
                "paired counts",
            )
        if ids[j, 1] not in orbits:
            continue
        orb = orbits[ids[j, 1]]
        gamma = float(orb["center_of_mass_velocity"])
        entry = next(q for q in rows(out / "orbits.csv") if int(q["row1"]) == j)
        adj = [(rv(r)[0] - curve(orb, r), rv(r)[1]) for r in a if ok(r)]
        close(median(abs(x - gamma) for x, s in adj), entry["med_abs"])
        close(min_k(adj, 0.5 + float(star[j, 1]["Ji"])), entry["kmin_rest"])
        for k in (3, 5):
            need(
                sum(abs(x - gamma) <= k * s + 0.5 for x, s in adj)
                == int(entry["within" + str(k)]),
                "SB1 point residuals",
            )
        if both:
            pts = [(*diff(x, y), curve(orb, x)) for x, y in both]
            for rec in rows(out / "scales.csv"):
                k, mult = int(rec["k"]), int(rec["alpha"])
                ranges = polygon(pts, k, 1 + J, D)
                close(ranges[0], rec["alpha_low"])
                close(ranges[1], rec["alpha_high"])
                test = [(x + mult * u, s) for x, s, u in pts]
                need(loss(test, k, 1 + J, D) == rec["drop"], "correction sign")
                close(min_k(test, 1 + J, D), rec["kmin"])
    print("Checked stars, matching (including 0.25 s), pair intervals, SB1 and scale polygons.")


def light_audit(source, out, ids):
    values = sorted(
        (float(x["g_obs_time"]), float(x["g_mag"]))
        for x in source["photo"]
        if x["source_id"] == ids[888354, 2]
        and x["transit_proc_flags"] == "564"
        and int(x["g_n_obs"]) >= 6
        and float(x["g_flux_error"]) > 0
    )
    t, y = np.array(values).T
    design = lambda t, f: (
        np.array([np.ones(len(t)), np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t)]).T
    )
    for r in rows(out / "scans.csv"):
        mask = {"early": t < 2705, "late": t >= 2705, "full": t > 0}[r["window"]]
        x, z = t[mask], y[mask]
        freq = 0.1 + np.arange(int(r["grid_n"])) / (12 * np.ptp(x))
        need(freq[-1] < 10 <= freq[-1] + freq[1] - freq[0], "frequency endpoints")
        peak = (-math.inf, 0.0)
        # Independent full search using the two-by-two normal equations.
        u = z - z.mean()
        for i in range(0, len(freq), 2048):
            g = freq[i : i + 2048]
            a = 2 * np.pi * g[:, None] * x
            c, s = np.cos(a), np.sin(a)
            c -= c.mean(1)[:, None]
            s -= s.mean(1)[:, None]
            h, l, v = (c * c).sum(1), (s * s).sum(1), (s * c).sum(1)
            p, q = c @ u, s @ u
            scores = (l * p * p + h * q * q - 2 * v * p * q) / ((h * l - v * v) * (u @ u))
            peak = max(peak, (scores.max(), 1 / g[scores.argmax()]))
        close(peak[0], r["coarse_R2"])
        close(peak[1], r["coarse_d"], 1e-8)
        f = 1 / float(r["peak_d"])
        m = design(x, f)
        sol = np.linalg.pinv(m) @ z
        close(1 - np.sum((z - m @ sol) ** 2) / (u @ u), r["R2"])
        if (~mask).any():
            residual = y[~mask] - design(t[~mask], f) @ sol
            close(
                1 - (residual @ residual) / np.sum((y[~mask] - z.mean()) ** 2),
                r["frozen_Q"],
                1e-5,
            )
        else:
            group = np.cumsum(np.r_[False, np.diff(x) > 1])
            dummies = np.eye(group.max() + 1)[group]
            big = np.column_stack([dummies, m[:, 1:]])
            sse = lambda X, z=z: np.sum((z - X @ (np.linalg.pinv(X) @ z)) ** 2)
            ref = next(
                a for a in rows(out / "runs.csv") if a["series"] == "G2" and a["gap_d"] == "1.0"
            )
            close(1 - sse(big) / sse(dummies), ref["partial_R2"], 1e-5)
    print("Checked 461145 coarse G frequencies, fit transfer and the within-group fit.")


def shape_audit(source, out, ids):
    # Compare native pixels, without interpolating to the main velocity grid.
    selected = {
        (int(r["row1"]), int(r["star"]))
        for r in rows(out / "cores.csv")
        if r["centre"] in ("reference", "partner")
    }
    rv4 = {r["source_id"]: float(r["radial_velocity_single"]) for r in source["single"]}
    lines = np.array([850.035, 854.444, 866.452])
    wave = np.linspace(846.0, 870.0, 961)
    for key in sorted(selected):
        j, i = key
        use = [
            r
            for r in source["spectrum"]
            if r["source_id"] == ids[key] and r["is_contaminated"] == "false"
        ]
        need(all(x["normalisation_method"] == "3" for x in use), "spectrum normalization")
        parse = lambda k, use=use: np.array(
            [[float(y) for y in r[k][1:-1].split(",")] for r in use]
        )
        f, sig = parse("flux"), parse("flux_error")
        good = np.isfinite(f) & np.isfinite(sig) & (sig > 0)
        weight = np.nanmedian(np.where(good, sig, np.nan), axis=1) ** -2
        den = weight @ good
        profile = (weight @ np.where(good, f, 0.0)) / np.maximum(den, 1e-12)
        ref = rv4[ids[j, 1] if i == 2 and j in (888354, 1469460) else ids[key]]
        shift = 299792.458 * (wave / lines[:, None] - 1) - ref
        results = []
        for width in (10, 15, 20):
            contrasts = []
            for v in shift:
                centre = profile[abs(v) <= width].mean()
                shoulders = [
                    profile[(sign * v >= 30) & (sign * v <= 65)].mean() for sign in (-1, 1)
                ]
                contrasts.append(centre - np.mean(shoulders))
            results.append(np.mean(contrasts))
        if key in ((1469460, 2), (888354, 2)):
            print(j, "native core contrasts (10, 15, 20):", np.round(results, 5))
            need(min(results) > 0.14 if j == 1469460 else max(map(abs, results)) < 0.01, "target")
        else:
            need(max(results) < 0, "reference")
    print("Native-pixel contrasts checked against the nine comparison stars.")


def spectral_audit(source, out, ids, orbits):
    """Alternative normalization and interpolation of the template score."""
    wave = np.linspace(846, 870, 961)
    lines = np.array([850.035, 854.444, 866.452])
    main = {r["source_id"]: r for r in source["single"]}
    old = {r["source_id"]: r for r in source["old"]}
    rv4 = {u: float(r["radial_velocity_single"]) for u, r in main.items()}
    data, refs = {}, {}
    tag = lambda r: (r["source_id"], r["transit_id"])
    eph = {tag(r): r for r in source["epoch"]}
    sm = np.exp(-np.square(np.arange(-32, 33)) / 162.0)
    sm /= sm.sum()
    for key, uid in ids.items():
        specs = sorted(
            (
                r
                for r in source["spectrum"]
                if r["source_id"] == uid and r["is_contaminated"] == "false"
            ),
            key=lambda r: int(r["transit_id"]),
        )
        num = lambda field, specs=specs: np.array(
            [np.fromstring(r[field].strip("()"), sep=",") for r in specs]
        )
        flux, error = num("flux"), num("flux_error")
        ok = np.isfinite(flux + error) & (error > 0)

        def blur(a):
            ext = np.pad(a, ((0, 0), (32, 32)))
            return np.lib.stride_tricks.sliding_window_view(ext, 65, axis=1) @ sm

        coverage = blur(ok.astype(float))
        background = blur(np.where(ok, flux, 0.0)) / np.maximum(coverage, 0.8)
        usable = ok & (coverage > 0.8)
        high = np.where(usable, flux - background, 0.0)
        weight = np.nanmedian(np.where(ok, error, np.nan), axis=1) ** -2
        data[key] = specs, high, weight, usable
        if (
            uid not in orbits
            and old[uid]["radial_velocity"]
            and abs(rv(old[uid])[0] - rv4[uid]) <= 3
            and float(main[uid]["radial_velocity_single_error"]) <= 1.2
        ):
            s = (weight @ high) / np.maximum(weight @ usable, 1e-12)
            u = np.interp(wave * (1 + rv4[uid] / 299792.458), wave, s)
            refs[key] = u / np.linalg.norm(u[40:-40])
    need(len(refs) == 9, "reference count")
    grid = np.arange(-400, 401)
    target = wave[None, :] / (1 + grid[:, None] / 299792.458)

    def clear(w):
        return np.minimum.reduce([abs(w - c) for c in lines])

    def stack(z, shifts):
        # Grid is uniform. Interpolate with integer shifts plus a fractional remainder.
        k = np.floor(shifts).astype(int)
        fraction = (shifts - k)[:, None]
        index = np.arange(100, 701)[None, :] + k[:, None]
        return (
            np.take_along_axis(z, index, 1) * (1 - fraction)
            + np.take_along_axis(z, index + 1, 1) * fraction
        )

    peak = lambda z: int(z.sum(axis=0).argmax() - 300)
    P = {r["window"]: float(r["peak_d"]) for r in rows(out / "scans.csv")}
    P["archive"] = float(source["rotation"][0]["best_rotation_period"])
    checks, gains = 0, 0
    for (j, i), (specs, hi, weights, good) in data.items():
        uid = ids[j, i]
        model = np.add.reduce([v for k, v in refs.items() if k[0] != j])
        tp = np.interp(target, wave, model)
        shifts = np.array([curve(orbits[uid], r) for r in specs]) if uid in orbits else None
        for band in ("full", "noCa"):
            inside = (wave >= 847) & (wave <= 869)
            if band == "noCa":
                inside &= clear(wave) > 1.32
                tp = np.where(clear(target) < 0.4, 0.0, tp)
            z = tp[:, inside]
            norm = np.maximum(good[:, inside] @ (z * z).T, 0.1 * (z * z).sum(1))
            score = ((hi[:, inside] * weights[:, None]) @ z.T) / np.sqrt(norm)
            for r in rows(out / "peaks.csv"):
                if (int(r["row1"]), int(r["star"]), r["mask"]) != (j, i, band):
                    continue
                v = stack(score, shifts) if r["aligned"] == "1" else score[:, 100:701]
                need(peak(v) == int(r["all"]), "alternate template peak")
                checks += 1
            for r in rows(out / "tracking.csv"):
                if (int(r["row1"]), int(r["star"]), r["mask"]) != (j, i, band):
                    continue
                q, shift = score, shifts
                if r["source"] != "SB1":
                    epoch = [eph[tag(a)] for a in specs]
                    obs = [a for a in epoch if a["rv_invalid_reason"] == "0"]
                    withheld = np.array([a["rv_invalid_reason"] != "0" for a in epoch])

                    def design(a, r=r):
                        m = np.array([float(b["obs_time_rv"]) for b in a]) * (
                            2 * np.pi / P[r["source"]]
                        )
                        return np.column_stack([np.ones_like(m), np.cos(m), np.sin(m)])

                    beta = np.linalg.pinv(design(obs)) @ np.array([rv(a)[0] for a in obs])
                    target_matrix = design(specs)[withheld, 1:]
                    shift = target_matrix @ beta[1:]
                    q = score[withheld]
                    jack = []
                    for h in range(len(obs)):
                        subset = obs[:h] + obs[h + 1 :]
                        est = np.linalg.pinv(design(subset)) @ np.array(
                            [rv(a)[0] for a in subset]
                        )
                        aligned = stack(q, target_matrix @ est[1:])
                        jack.append(aligned.sum(0).max() / q[:, 100:701].sum(0).max())
                    close(min(jack), r["omit_rv_low"])
                    close(max(jack), r["omit_rv_high"])
                denom = q[:, 100:701].sum(0).max()
                close(stack(q, shift).sum(0).max() / denom, r["gain"])
                close(stack(q, -shift).sum(0).max() / denom, r["reverse"])
                need(peak(stack(q, shift)) == int(r["aligned"]), "predicted shift")
                moved = stack(q, shift)
                omitted = []
                for h in range(len(q)):
                    keep = np.arange(len(q)) != h
                    omitted.append(moved[keep].sum(0).max() / q[keep, 100:701].sum(0).max())
                close(min(omitted), r["omit_spectrum_low"])
                close(max(omitted), r["omit_spectrum_high"])
                gains += 1
    need((checks, gains) == (64, 12), "coverage of spectral checks")
    print("Checked 64 empirical template peaks and 12 forward/reverse shift comparisons.")


def main(folder, out, files):
    source = {}
    for r in rows(HERE / "inputs.csv"):
        path = folder / (r["subset"] + ".csv")
        need(
            hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], "raw projection changed"
        )
        source[r["subset"]] = rows(path)
    pairs = {int(r["row1"]) for r in rows(out / "pairs.csv")}
    ids = {
        (int(r["row1"]), i): r["source_id" + str(i)]
        for r in rows(files / "wide-high-acc" / "pairs.csv")
        if int(r["row1"]) in pairs
        for i in (1, 2)
    }
    need(len(set(ids.values())) == 30, "source order")
    o = {r["source_id"]: r for r in source["orbit"]}
    velocity_audit(source, out, ids, o)
    light_audit(source, out, ids)
    shape_audit(source, out, ids)
    spectral_audit(source, out, ids, o)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--files", type=Path, default=HERE.parent)
    a = parser.parse_args()
    main(a.folder, a.output, a.files)
