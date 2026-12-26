"""Line-shape diagnostics and empirical template peaks. No released spectra.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

from collections import defaultdict
from dataclasses import dataclass

import numpy as np
from data import PHOTO, TIME_CUT, check, read, val, velocity, write
from motion import offset, valid
from photometry import fit, harmonics

C = 299792.458
W = 846.0 + 0.025 * np.arange(961)
CA = np.array([850.035, 854.444, 866.452])
GRID = np.arange(-400.0, 401.0)
V = GRID[100:-100]
MID = abs(W - 858.0) <= 11.0
OUT = MID & (np.min(abs(W[:, None] - CA), axis=1) > 1.32)
KERNEL = np.exp(-0.5 * (np.arange(-32.0, 33.0) / 9.0) ** 2)
KERNEL /= KERNEL.sum()
CASES = {(888354, 2), (1469460, 2)}


def array(row, key):
    f = np.fromstring(row[key].strip("()"), sep=",")
    check(f.shape == W.shape, "wavelength bins")
    return f


def highpass(x):
    ok = np.isfinite(x)
    count = np.convolve(ok.astype(float), KERNEL, mode="same")
    smooth = np.convolve(np.where(ok, x, 0.0), KERNEL, mode="same")
    return np.where(ok & (count > 0.8), x - smooth / np.maximum(count, 0.8), np.nan)


def weighted(data, weights):
    w = weights.reshape((-1,) + (1,) * (data.ndim - 1))
    den = np.sum(np.isfinite(data) * w, axis=0)
    return np.nansum(data * w, axis=0) / np.maximum(den, 1e-12)


@dataclass
class Stack:
    raw: np.ndarray
    days: np.ndarray
    valid_rv: np.ndarray
    hp: np.ndarray
    weight: np.ndarray
    early: np.ndarray
    plain: np.ndarray
    shifts: np.ndarray
    ref: float
    count: int

    def groups(self):
        return dict(
            all=self.weight > 0,
            early=self.early,
            late=~self.early,
            plain=self.plain,
            deblended=~self.plain,
        )


def prepare(sel, t):
    spectra = defaultdict(list)
    counts = defaultdict(int)
    for pair, s in sorted(t["spectrum"].items()):
        u, _ = pair
        counts[u] += 1
        e = t["epoch"][pair]
        if (
            s["normalisation_method"] != "3"
            or s["is_contaminated"] != "false"
            or e["emission_lines"] != "false"
            or e["rv_assumed_sb2"] != "false"
            or int(e["rv_invalid_reason"]) & ((1 << 8) | (1 << 15))
        ):
            continue
        flux, err = array(s, "flux"), array(s, "flux_error")
        ok = np.isfinite(flux) & np.isfinite(err) & (err > 0)
        if ok.sum() < 480:
            continue
        x = np.where(ok, flux, np.nan)
        spectra[u].append((s, x, highpass(x), 1.0 / np.median(err[ok]) ** 2, valid(e)))
    stacks, refs = {}, {}
    for key, u in sel.keys.items():
        rows, flux, data, w, good = zip(*spectra[u])
        days = np.array([val(r, "obs_time_rv") for r in rows])
        plain = np.array([int(r["deblended_ccds"]) == 0 for r in rows])
        drift = np.zeros_like(days)
        v, sig = velocity(t["single"][u], "radial_velocity_single")
        old = velocity(t["old"][u])
        if u in t["orbit"]:
            drift = np.array([offset(t["orbit"][u], day) for day in days])
        group = Stack(
            np.asarray(flux),
            days,
            np.asarray(good),
            np.asarray(data),
            np.asarray(w),
            days < TIME_CUT,
            plain,
            drift,
            v,
            counts[u],
        )
        stacks[key] = group
        if u not in t["orbit"] and old and sig <= 1.2 and abs(old[0] - v) <= 3:
            profile = weighted(group.hp, group.weight)
            rest = np.interp(W * (1 + v / C), W, profile)
            refs[key] = rest / np.linalg.norm(rest[MID])
    check(len(refs) == 9, "template set")
    check(
        sum(s.count for s in stacks.values()) == 974
        and sum(len(s.raw) for s in stacks.values()) == 970,
        "spectral sample",
    )
    return stacks, refs


def bank(template):
    return np.array([np.interp(W / (1 + v / C), W, template) for v in GRID])


def correlate(s, shifted, mask):
    tp = shifted[:, mask].copy()
    if mask is OUT:
        rest = W[mask][None, :] / (1 + GRID[:, None] / C)
        for l in CA:
            tp[abs(rest - l) < 0.4] = 0.0
    tp /= np.linalg.norm(tp, axis=1, keepdims=True)
    data = s.hp[:, mask]
    # Normalize separately on the pixels available in each transit.
    norm = np.isfinite(data).astype(float) @ (tp * tp).T
    num = np.nan_to_num(data) @ tp.T
    return num * s.weight[:, None] / np.sqrt(np.maximum(0.10, norm))


def align(scores, shifts):
    check(np.max(abs(shifts)) < 100, "alignment margin")
    return np.stack([np.interp(V + shift, GRID, row) for row, shift in zip(scores, shifts)])


def peak(scores):
    check(np.isfinite(scores).all() and np.ptp(scores) > 0, "degenerate scan")
    return int(V[np.argmax(scores)])


def summary(s, scores):
    total = scores.sum(axis=0)
    results = {}
    for name, mask in s.groups().items():
        results["n_" + name] = int(mask.sum())
        results[name] = peak(scores[mask].sum(axis=0)) if mask.any() else None
    omit = V[np.argmax(total[None, :] - scores, axis=1)]
    results.update(
        equal=peak((scores / s.weight[:, None]).sum(axis=0)),
        omit_min=int(omit.min()),
        omit_max=int(omit.max()),
    )
    return results


def empirical(stacks, refs, sel, t):
    rows = []
    for (j, side), s in stacks.items():
        other = {key: v for key, v in refs.items() if key[0] != j}
        shifted = bank(np.mean(list(other.values()), axis=0))
        for name, mask in [("full", MID), ("noCa", OUT)]:
            score = correlate(s, shifted, mask)
            leave = []
            if (j, side) in CASES:
                for gone in other:
                    tmp = np.mean([v for k, v in other.items() if k != gone], axis=0)
                    test = correlate(s, bank(tmp), mask)
                    leave.append(peak(test[:, 100:-100].sum(axis=0)))
            for orbit in [0, 1] if np.any(s.shifts) else [0]:
                part = align(score, s.shifts) if orbit else score[:, 100:-100]
                diag = summary(s, part)
                ref = (j, side) in refs
                near = {}
                if sel.cases.get(j) == side:
                    old = velocity(t["old"][sel.keys[j, side]])[0]
                    for split in ("all", "early", "late", "plain"):
                        p = diag[split]
                        near["near4_" + split] = int(abs(p - s.ref) < abs(p - old))
                else:
                    near = {"near4_" + k: None for k in ("all", "early", "late", "plain")}
                rows.append(
                    dict(
                        row1=j,
                        star=side,
                        reference=int(ref),
                        mask=name,
                        aligned=orbit,
                        templates=len(other),
                        spectra=s.count,
                        **diag,
                        omit_ref_min=min(leave) if leave else None,
                        omit_ref_max=max(leave) if leave else None,
                        ref_abs_diff=round(abs(diag["all"] - s.ref), 4) if ref else None,
                        **near,
                    )
                )
    return rows


def ca_scores(s):
    # Narrow minus broad absorption signal. Weight per transit, not per pixel.
    parts = []
    for line in CA:
        vel = C * (W / line - 1.0)
        keep = abs(vel) < 720
        dv = vel[keep][None, :] - GRID[:, None]
        data = s.raw[:, keep]

        def smooth(width, dv=dv, data=data):
            f = np.exp(-0.5 * (dv / width) ** 2)
            f /= f.sum(axis=1, keepdims=True)
            den = np.isfinite(data).astype(float) @ f.T
            return (np.nan_to_num(data) @ f.T) / np.maximum(den, 1e-9), den > 0.75

        wide, ok = smooth(70.0)
        narrow, good = smooth(16.0)
        parts.append(np.where(ok & good, wide - narrow, 0.0) * s.weight[:, None])
    return np.stack(parts)


def calcium(stacks, refs, sel, t):
    rows = []
    for (j, side), s in stacks.items():
        orb = bool(np.any(s.shifts))
        if not orb and (j, side) not in CASES and (j, side) not in refs:
            continue
        centre = val(t["orbit"][sel.keys[j, side]], "center_of_mass_velocity") if orb else s.ref
        p = ca_scores(s)
        curves = np.stack([align(v, s.shifts) for v in p])
        for group, mask in s.groups().items():
            if group != "all" and (j, side) not in CASES:
                continue
            if not mask.any():
                continue
            summed = curves[:, mask].sum(axis=1)
            combined = peak(summed.mean(axis=0))
            lines = [peak(z) for z in summed]
            row = dict(
                row1=j,
                star=side,
                aligned=int(orb),
                group=group,
                n=int(mask.sum()),
                triplet=combined,
                line1=lines[0],
                line2=lines[1],
                line3=lines[2],
                range_kms=max(lines) - min(lines),
                offset_control=None if (j, side) in CASES else round(combined - centre, 5),
            )
            rows.append(row)
    return rows


def contrast(profile):
    v = np.arange(-65, 66, 5)
    mid = profile[:, abs(v) <= 10].mean(axis=1)
    blue = profile[:, v <= -30].mean(axis=1)
    red = profile[:, v >= 30].mean(axis=1)
    return mid - (red + blue) / 2, (mid - blue).mean(), (mid - red).mean()


def cores(stacks, refs, sel, t):
    rows = []
    for key, s in stacks.items():
        j, side = key
        if key in refs:
            centres = dict(reference=s.ref)
        elif key in CASES:
            old = velocity(t["old"][sel.keys[key]])[0]
            centres = dict(partner=stacks[j, 1].ref, dr3=old, dr4=s.ref)
        else:
            continue
        for centre, base in centres.items():
            wave = CA[:, None] * (1 + (base + np.arange(-65, 66, 5)[None, :]) / C)
            samples = np.array([np.interp(wave, W, f) for f in s.raw])
            for label, mask in s.groups().items():
                if centre != "partner" and label != "all":
                    continue
                x, w = samples[mask], s.weight[mask]
                check(len(x) > 1 and (np.isfinite(x).sum(axis=0) > 1).all(), "profile coverage")
                a, b, c = contrast(weighted(x, w))
                eq = contrast(weighted(x, np.ones_like(w)))[0].mean()
                omit = []
                for h in range(len(w)):
                    keep = np.arange(len(w)) != h
                    omit.append(contrast(weighted(x[keep], w[keep]))[0].mean())
                rows.append(
                    dict(
                        row1=j,
                        star=side,
                        centre=centre,
                        group=label,
                        n=len(x),
                        mean=round(a.mean(), 6),
                        line1=round(a[0], 6),
                        line2=round(a[1], 6),
                        line3=round(a[2], 6),
                        core_blue=round(b, 6),
                        core_red=round(c, 6),
                        equal=round(eq, 6),
                        omit_min=round(min(omit), 6),
                        omit_max=round(max(omit), 6),
                    )
                )
    return rows


def tracking(stacks, refs, sel, t, out):
    """Compare prescribed shifts, the reverse and no shift on exactly the same spectra."""
    periods = {r["window"]: float(r["peak_d"]) for r in read(out / "scans.csv")}
    uid = sel.keys[PHOTO, 2]
    periods["archive"] = val(t["rotation"][uid], "best_rotation_period")
    x, y = np.array(
        sorted(
            (val(r, "obs_time_rv"), velocity(r)[0])
            for (u, _), r in t["epoch"].items()
            if u == uid and valid(r)
        )
    ).T
    rows = []
    for key in [(1641997, 1), (1580247, 1), (PHOTO, 2)]:
        j, side = key
        s = stacks[key]
        tp = bank(np.mean([r for k, r in refs.items() if k[0] != j], axis=0))
        if j == PHOTO:
            # Fit only the 8 usable RVs. Use their time-varying term on the other spectra.
            subset = ~s.valid_rv
            check(len(x) == s.valid_rv.sum() == 8 and subset.sum() == 61, "disjoint split")
            tracks = {}
            for label, p in periods.items():
                co = fit(x, y, 1 / p)[2]
                tracks[label] = harmonics(s.days[subset], 1 / p) @ co[1:]
        else:
            subset = s.weight > 0
            tracks = {"SB1": s.shifts}
        for mask_name, mask in [("full", MID), ("noCa", OUT)]:
            scores = correlate(s, tp, mask)[subset]
            baseline = scores[:, 100:-100].sum(axis=0)
            check(baseline.max() > 0, "nonpositive reference score")
            for label, track in tracks.items():
                forward = align(scores, track).sum(axis=0)
                reverse = align(scores, -track).sum(axis=0)
                base = scores[:, 100:-100]
                omitted = (forward - align(scores, track)).max(axis=1) / (baseline - base).max(
                    axis=1
                )
                refits = []
                if j == PHOTO:
                    for i in range(len(x)):
                        keep = np.arange(len(x)) != i
                        freq = 1 / periods[label]
                        beta = fit(x[keep], y[keep], freq)[2]
                        change = harmonics(s.days[subset], freq) @ beta[1:]
                        refits.append(align(scores, change).sum(axis=0).max() / baseline.max())
                best = None
                if j != PHOTO:
                    grid = np.arange(-150, 151) / 100.0
                    gains = [align(scores, a * track).sum(axis=0).max() for a in grid]
                    best = grid[np.argmax(gains)]
                rows.append(
                    dict(
                        row1=j,
                        star=side,
                        source=label,
                        mask=mask_name,
                        n=len(scores),
                        unshifted=peak(baseline),
                        aligned=peak(forward),
                        gain=round(forward.max() / baseline.max(), 6),
                        reverse=round(reverse.max() / baseline.max(), 6),
                        best_scale=best,
                        omit_spectrum_low=round(omitted.min(), 6),
                        omit_spectrum_high=round(omitted.max(), 6),
                        omit_rv_low=round(min(refits), 6) if refits else None,
                        omit_rv_high=round(max(refits), 6) if refits else None,
                    )
                )
    return rows


def run(sel, t, out):
    stacks, refs = prepare(sel, t)
    write(out / "peaks.csv", empirical(stacks, refs, sel, t))
    write(out / "calcium.csv", calcium(stacks, refs, sel, t))
    write(out / "cores.csv", cores(stacks, refs, sel, t))
    write(out / "tracking.csv", tracking(stacks, refs, sel, t, out))
