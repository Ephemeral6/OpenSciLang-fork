"""Independent check of the 888354 items of wide-rv-epochs (RV epochs and G period).
GavinNull with Claude Opus 5.5, CC BY 4.0. Does not import the author's code.

usage: python verify888354.py EPOCH_CSV PHOTO_CSV SAMPLE_CSV [ROT_CSV]
EPOCH_CSV: DataLink EPOCH_PARAMETERS_RVS_SINGLE (Gaia DR4, VALID_DATA=false) for both stars.
PHOTO_CSV: DataLink EPOCH_PHOTOMETRY (Gaia DR4) for both stars.
ROT_CSV: gaiadr4.vari_rotation_modulation (source_id, best_rotation_period); needed for the
catalogue-period comparison and the two RV R^2 values.
"""
import csv
import json
import math
import statistics
import sys
from fractions import Fraction as Fr

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from common import bounds, load_sample  # noqa: E402

S1, S2 = 4959278447543917056, 4959278447543916928
ep_csv, ph_csv, sample_csv = sys.argv[1:4]
s = load_sample(sample_csv)[888354]
assert (int(s["source_id1"]), int(s["source_id2"])) == (S1, S2)
mb = bounds(s)
Dr, Jr, J2r = mb["D_r"], mb["J_r"], mb["J2_r"]
out = dict(D=Dr, J=Jr, J2=J2r)

# RV epochs
ep = {}
for r in csv.DictReader(open(ep_csv, encoding="utf-8-sig")):
    ep.setdefault(int(r["source_id"]), []).append(r)
ok = lambda r: r["rv_validity_flag"] == "true" and r["radial_velocity"] != "" and float(r["radial_velocity_error"]) > 0
out.update(records=[len(ep[S1]), len(ep[S2])], valid=[sum(map(ok, ep[S1])), sum(map(ok, ep[S2]))])
common = [(a, b) for a in ep[S1] for b in ep[S2] if abs(float(a["obs_time_rv"]) - float(b["obs_time_rv"])) < 1e-4]
assert len({a["transit_id"] for a, _ in common}) == len(common) == len({b["transit_id"] for _, b in common})
m = [(a, b) for a, b in common if ok(a) and ok(b)]
Q = Fr
d = [(Q(b["radial_velocity"]) - Q(a["radial_velocity"]), Q(a["radial_velocity_error"]) + Q(b["radial_velocity_error"])) for a, b in m]
out.update(common=len(common), matched=len(m), median_diff=float(statistics.median(x for x, _ in d)))
p2 = 1 + Q(str(Jr))
for k in (3, 5):
    hi_n = sum(x - k * e - p2 > Q(str(Dr)) for x, e in d)
    lo_n = sum(x + k * e + p2 < -Q(str(Dr)) for x, e in d)
    out[f"gate{k}_above_below"] = [hi_n, lo_n]
E = d + [(Fr(0), Fr(0))]
pe = [p2] * len(d) + [Q(str(Dr))]
out["paired_kmin_with_D"] = float(max([Fr(0)] + [(E[i][0] - E[j][0] - pe[i] - pe[j]) / (E[i][1] + E[j][1])
                                                for i in range(len(E)) for j in range(len(E)) if i != j]))


def kmin_star(rs_, p):
    v = [(Q(r["radial_velocity"]), Q(r["radial_velocity_error"])) for r in rs_]
    return max([Fr(0)] + [(abs(v[i][0] - v[j][0]) - 2 * p) / (v[i][1] + v[j][1]) for i in range(len(v)) for j in range(i + 1, len(v))]), v


p1 = Fr(1, 2) + Q(str(J2r))
k7, _ = kmin_star([b for _, b in m], p1)
k8, v8 = kmin_star([r for r in ep[S2] if ok(r)], p1)
# bias b needed at k=5 for all 8 valid: max (|xi-xj| - 5(si+sj))/2 - J2
bneed = max((abs(v8[i][0] - v8[j][0]) - 5 * (v8[i][1] + v8[j][1])) / 2 for i in range(8) for j in range(i + 1, 8)) - Q(str(J2r))
out.update(star2_kmin_matched7=float(k7), star2_kmin_all8=float(k8), star2_b_needed_k5=float(bneed))


def common_interval(v, k, p):
    return max(x - k * e - p for x, e in v), min(x + k * e + p for x, e in v)


lo, hi = common_interval(v8, k8, p1)
lo2, hi2 = common_interval(v8, k8 - Fr(1, 10**6), p1)
lo3, hi3 = common_interval(v8, Fr(5), p1 + Fr("0.0684"))  # b = 0.5684 just above the stated 0.569 need
lo4, hi4 = common_interval(v8, Fr(5), p1 + Fr("0.0683"))  # b = 0.5683, just below
out.update(star2_point_at_kmin=lo == hi, neg_k_minus_1em6_empty=lo2 > hi2,
           k5_b05684_nonempty=lo3 <= hi3, neg_k5_b05683_empty=lo4 > hi4)

# G photometry of star 2
rows = [r for r in csv.DictReader(open(ph_csv, encoding="utf-8-sig")) if int(r["source_id"]) == S2]
g = [(float(r["g_obs_time"]), float(r["g_mag"])) for r in rows
     if r["transit_proc_flags"] == "564" and r["g_obs_time"] and r["g_mag"] and r["g_flux_error"]
     and float(r["g_flux_error"]) > 0 and int(r["g_n_obs"] or 0) >= 6 and math.isfinite(float(r["g_mag"]))]
t_all, m_all = np.array([x for x, _ in g]), np.array([y for _, y in g])
out["photometry_n"] = [len(rows), len(g)]


def design(t, fr):
    ph = 2 * np.pi * fr * (t - 2705.0)
    return np.column_stack([np.ones_like(t), np.cos(ph), np.sin(ph)])


def r2(t, y, fr):
    X = design(t, fr)
    c, *_ = np.linalg.lstsq(X, y, rcond=None)
    return 1 - np.sum((y - X @ c) ** 2) / np.sum((y - y.mean()) ** 2), c


def scan(t, y):
    Tspan = t.max() - t.min()
    step = 1 / (12 * Tspan)
    fr = np.arange(0.1, 10, step)
    yy = y - y.mean()
    best = (-1, None)
    # vectorised R^2 via orthogonal projection per frequency (batched)
    vals = np.empty(fr.size)
    for i0 in range(0, fr.size, 4000):
        F = fr[i0:i0 + 4000][:, None]
        ph = 2 * np.pi * F * (t[None, :] - 2705.0)
        cc, ss = np.cos(ph), np.sin(ph)
        cc -= cc.mean(1, keepdims=True)
        ss -= ss.mean(1, keepdims=True)
        a11, a22, a12 = (cc * cc).sum(1), (ss * ss).sum(1), (cc * ss).sum(1)
        b1, b2 = (cc * yy).sum(1), (ss * yy).sum(1)
        det = a11 * a22 - a12**2
        vals[i0:i0 + 4000] = (a22 * b1**2 - 2 * a12 * b1 * b2 + a11 * b2**2) / det / (yy @ yy)
    j = int(np.argmax(vals))
    fine = np.linspace(fr[j] - step, fr[j] + step, 4001)
    fv = [r2(t, y, x)[0] for x in fine]
    fb = fine[int(np.argmax(fv))]
    return fb, max(fv)


res = {}
segs = {"all": np.ones_like(t_all, bool), "early": t_all < 2705, "late": t_all >= 2705}
for name, msk in segs.items():
    fb, rr = scan(t_all[msk], m_all[msk])
    res[name] = dict(n=int(msk.sum()), period=1 / fb, R2=rr, freq=fb)
for tr, te in (("early", "late"), ("late", "early")):
    _, c = r2(t_all[segs[tr]], m_all[segs[tr]], res[tr]["freq"])
    yt = m_all[segs[te]]
    pred = design(t_all[segs[te]], res[tr]["freq"]) @ c
    res[tr]["Q_on_other"] = 1 - np.sum((yt - pred) ** 2) / np.sum((yt - m_all[segs[tr]].mean()) ** 2)
res["late_refit_early_freq_R2"] = r2(t_all[segs["late"]], m_all[segs["late"]], res["early"]["freq"])[0]
# negative control: same scan on star 1 (companion), and on star 2 with shuffled magnitudes
rows1 = [r for r in csv.DictReader(open(ph_csv, encoding="utf-8-sig")) if int(r["source_id"]) == S1]
g1 = [(float(r["g_obs_time"]), float(r["g_mag"])) for r in rows1
      if r["transit_proc_flags"] == "564" and r["g_obs_time"] and r["g_mag"] and r["g_flux_error"]
      and float(r["g_flux_error"]) > 0 and int(r["g_n_obs"] or 0) >= 6]
t1, y1 = np.array([x for x, _ in g1]), np.array([y for _, y in g1])
res["star1_R2_at_star2_period"] = r2(t1, y1, res["all"]["freq"])[0]
res["star1_n"] = len(g1)
fa = res["all"]["freq"]
res["G_half_amplitude"] = float(np.hypot(*r2(t_all, m_all, fa)[1][1:]))
for band in ("bp", "rp"):
    gb = [(float(r[band + "_obs_time"]), float(r[band + "_mag"])) for r in rows
          if r["transit_proc_flags"] == "564" and r[band + "_obs_time"] and r[band + "_mag"] and r[band + "_flux_error"]
          and float(r[band + "_flux_error"]) > 0 and math.isfinite(float(r[band + "_mag"]))]
    res[band + "_n_R2_at_G_period"] = [len(gb), r2(np.array([x for x, _ in gb]), np.array([y for _, y in gb]), fa)[0]]
# 8 valid RVs of star 2 fitted with the photometric period and with the catalogue period
if len(sys.argv) > 4:
    rot = {int(r["source_id"]): r for r in csv.DictReader(open(sys.argv[4], encoding="utf-8-sig"))}
    Pcat = float(rot[S2]["best_rotation_period"])
    tv = np.array([float(r["obs_time_rv"]) for r in ep[S2] if ok(r)])
    vv = np.array([float(r["radial_velocity"]) for r in ep[S2] if ok(r)])
    res["catalogue_period"] = Pcat
    res["period_diff_s"] = (1 / fa - Pcat) * 86400
    res["RV_R2_at_G_period"] = r2(tv, vv, fa)[0]
    res["RV_R2_at_catalogue_period"] = r2(tv, vv, 1 / Pcat)[0]
rng = np.random.default_rng(20261226)
res["neg_shuffled_best_R2"] = [round(scan(t_all, rng.permutation(m_all))[1], 3) for _ in range(5)]
out["photometry"] = res
print(json.dumps(out, indent=1, default=float))
