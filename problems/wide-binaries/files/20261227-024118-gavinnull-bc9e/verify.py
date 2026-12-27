"""Independent check of wide-rv-epochs for rows 1641997 and 1580247.
Written from the record's stated definitions; does not import the author's code.
GavinNull with Claude Opus 5.5, CC BY 4.0.

usage: python verify.py DATA_DIR SAMPLE_CSV   (needs mpmath; common.py alongside)
DATA_DIR holds Gaia archive projections: epoch.csv (DataLink EPOCH_PARAMETERS_RVS_SINGLE,
VALID_DATA=false), orbit.csv (gaiadr4.nss_two_body_orbit, SB1), single.csv
(gaiadr4.all_source_rvs), main.csv (gaiadr4.gaia_source), old.csv (gaiadr3.gaia_source).
SAMPLE_CSV is wide-orbit-feasibility/sample.csv (EDR3 inputs).
"""
import csv
import json
import math
import random
import statistics
import sys
from fractions import Fraction as Fr
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import D0, bounds, load_sample  # noqa: E402

mp.mp.dps = 40
DATA, SAMPLE = Path(sys.argv[1]), Path(sys.argv[2])
PAIRS = {1641997: (930214565412054528, 930214569703170816),
         1580247: (599374888160485120, 599374888160485760)}
B = Fr(1, 2)  # per-star bias allowance, km/s
OUT = {}


def rows(name):
    with open(DATA / name, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def byid(name):
    return {int(r["source_id"]): r for r in rows(name)}


# ---------- 1. motion bounds from EDR3 (methods.md sections 3 and 5) ----------
sample = load_sample(SAMPLE)
MB = {}
for row in PAIRS:
    s = sample[row]
    assert (int(s["source_id1"]), int(s["source_id2"])) == PAIRS[row]
    MB[row] = dict(D0=D0(s), **bounds(s))
OUT["motion"] = MB

# ---------- 2. catalogue RVs: flips and DR3/DR4 contrasts ----------
single, main, old, orbit = byid("single.csv"), byid("main.csv"), byid("old.csv"), byid("orbit.csv")
flip = {}
for row, (i1, i2) in PAIRS.items():
    def L(tab, key="radial_velocity"):
        if tab[i1][key] == "" or tab[i2][key] == "":
            return None
        c = float(tab[i2][key]) - float(tab[i1][key])
        H = 3 * (float(tab[i1][key + "_error"]) + float(tab[i2][key + "_error"])) + 1
        return dict(c=c, H=H, L_minus_D0=abs(c) - H - MB[row]["D0"])
    flip[row] = dict(dr4_single=L(single, "radial_velocity_single"), dr4_main=L(main), dr3=L(old),
                     main_origin_star1=main[i1]["radial_velocity_origin"])
OUT["catalogue"] = flip

# ---------- 3. epochs, transit matching, Kepler model ----------
ep = {}
for r in rows("epoch.csv"):
    ep.setdefault(int(r["source_id"]), []).append(r)


def valid(r):
    if r["rv_validity_flag"] != "true" or r["radial_velocity"] == "" or r["radial_velocity_error"] == "":
        return False
    v, e = float(r["radial_velocity"]), float(r["radial_velocity_error"])
    return math.isfinite(v) and math.isfinite(e) and e > 0


def u_model(o, t):
    """K[cos(nu+w)+e cos w] via true anomaly, 40 digits; t in BJD(TCB)-2455197.5."""
    P, e, Tp = mp.mpf(o["period"]), mp.mpf(o["eccentricity"]), mp.mpf(o["t_periastron"])
    w, Kp = mp.radians(mp.mpf(o["arg_periastron"])), mp.mpf(o["semi_amplitude_primary"])
    M = 2 * mp.pi * mp.frac((mp.mpf(t) - mp.mpf("2739.375") - Tp) / P)
    E = mp.findroot(lambda E: E - e * mp.sin(E) - M, M + e * mp.sin(M))
    nu = 2 * mp.atan2(mp.sqrt(1 + e) * mp.sin(E / 2), mp.sqrt(1 - e) * mp.cos(E / 2))
    return Kp * (mp.cos(nu + w) + e * mp.cos(w))


def u_float(o, t, P=None):
    P = P or float(o["period"])
    e, w, Kp = float(o["eccentricity"]), math.radians(float(o["arg_periastron"])), float(o["semi_amplitude_primary"])
    M = 2 * math.pi * (((t - 2739.375 - float(o["t_periastron"])) / P) % 1.0)
    E = M
    for _ in range(60):
        E -= (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
    nu = 2 * math.atan2(math.sqrt(1 + e) * math.sin(E / 2), math.sqrt(1 - e) * math.cos(E / 2))
    return Kp * (math.cos(nu + w) + e * math.cos(w))


Q = lambda s: Fr(s)  # exact decimal value of the archive string
ST = {}
for row, (i1, i2) in PAIRS.items():
    o = orbit[i1]
    assert o["solution_type"] == "SB1" and o["velocity_scan_angle_cosine1"] == "" == o["velocity_scan_angle_sine1"]
    info = {}
    for star, sid in ((1, i1), (2, i2)):
        recs = ep.get(sid, [])
        info[f"star{star}_records"] = len(recs)
        info[f"star{star}_valid"] = sum(valid(r) for r in recs)
    # match transits by obs_time_rv (no transit_id decoding)
    tol = 1e-4  # day = 8.64 s
    t2 = [(float(r["obs_time_rv"]), r) for r in ep.get(i2, [])]
    common, maxdt = [], 0.0
    for r1 in ep[i1]:
        t1 = float(r1["obs_time_rv"])
        hit = [r2 for t, r2 in t2 if abs(t - t1) < tol]
        assert len(hit) <= 1
        if hit:
            common.append((r1, hit[0]))
            maxdt = max(maxdt, abs(float(hit[0]["obs_time_rv"]) - t1) * 86400)
    assert len({id(b) for _, b in common}) == len(common)
    # nearest non-matching neighbour, to show the tolerance is unambiguous
    gap = min(abs(float(a["obs_time_rv"]) - t) for a in ep[i1] for t, _ in t2
              if abs(float(a["obs_time_rv"]) - t) >= tol) * 86400 if t2 else None
    info.update(common=len(common), matched=sum(valid(a) and valid(b) for a, b in common),
                max_dt_s=maxdt, nearest_other_s=gap,
                max_transit_id_diff=max((abs(int(a["transit_id"]) - int(b["transit_id"])) for a, b in common), default=None))
    # orbit statistics on star 1 valid epochs
    v1 = [r for r in ep[i1] if valid(r)]
    um = [u_model(o, r["obs_time_rv"]) for r in v1]
    uf = [u_float(o, float(r["obs_time_rv"])) for r in v1]
    vv = [float(r["radial_velocity"]) for r in v1]
    gam = float(o["center_of_mass_velocity"])
    res = [v - gam - float(u) for v, u in zip(vv, um)]
    info.update(float_vs_mp_max=float(max(abs(a - b) for a, b in zip(uf, um))),
                corr=statistics.correlation(vv, [float(u) for u in um]),
                med_abs_res=statistics.median(abs(x) for x in res), max_abs_res=max(abs(x) for x in res),
                pred_minus_gamma_median=statistics.median(float(u) for u in um),
                meas_minus_gamma_median=statistics.median(v - gam for v in vv))
    jworst = max(range(len(res)), key=lambda j: abs(res[j]))
    info["worst_half3"] = 3 * float(v1[jworst]["radial_velocity_error"]) + 0.5 + MB[row]["J1_r"]
    ST[row] = dict(info=info, o=o, v1=v1, um=um, common=common)
    # worst paired residual at alpha=1 for the same transit
    pr = [(float(b["radial_velocity"]) - float(a["radial_velocity"]) + float(u_model(o, a["obs_time_rv"])),
           3 * (float(a["radial_velocity_error"]) + float(b["radial_velocity_error"])) + 1 + MB[row]["J_r"],
           abs(float(a["radial_velocity"]) - gam - float(u_model(o, a["obs_time_rv"]))))
          for a, b in common if valid(a) and valid(b)]
    if pr:
        w = max(pr, key=lambda x: x[2])
        info.update(worst_pair_d=w[0], worst_pair_half3=w[1])

# ---------- 4. exact interval algebra over all real alpha ----------
# element (x, u, s, p): interval x + u*alpha +- (s*k + p)


def elems_star1(row, only_matched=False):
    st, mb = ST[row], MB[row]
    p = B + Fr(str(mb["J1_r"]))
    recs = [(a, um) for a, um in zip(st["v1"], st["um"])]
    if only_matched:
        keep = {a["transit_id"] for a, b in st["common"] if valid(a) and valid(b)}
        recs = [x for x in recs if x[0]["transit_id"] in keep]
    return [(Q(a["radial_velocity"]), -Fr(mp.nstr(um, 30)), Q(a["radial_velocity_error"]), p) for a, um in recs]


def elems_star2(row):
    i2 = PAIRS[row][1]
    p = B + Fr(str(MB[row]["J2_r"]))
    return [(Q(r["radial_velocity"]), Fr(0), Q(r["radial_velocity_error"]), p) for r in ep[i2] if valid(r)]


def elems_pair(row, gate=True):
    st, mb = ST[row], MB[row]
    p = 2 * B + Fr(str(mb["J_r"]))
    out = [(Q(b["radial_velocity"]) - Q(a["radial_velocity"]), Fr(mp.nstr(u_model(st["o"], a["obs_time_rv"]), 30)),
            Q(a["radial_velocity_error"]) + Q(b["radial_velocity_error"]), p)
           for a, b in st["common"] if valid(a) and valid(b)]
    if gate:
        out.append((Fr(0), Fr(0), Fr(0), Fr(str(mb["D_r"]))))
    return out


def interval(E, alpha, k):
    lo = max(x + u * alpha - (s * k + p) for x, u, s, p in E)
    hi = min(x + u * alpha + (s * k + p) for x, u, s, p in E)
    return lo, hi


def lines(E):
    """k >= m*alpha + c for every ordered pair; plus k >= 0."""
    L = {Fr(0): Fr(0)}
    for i, (xi, ui, si, pi) in enumerate(E):
        for j, (xj, uj, sj, pj) in enumerate(E):
            if i != j:
                d = si + sj
                assert d > 0
                m, c = (ui - uj) / d, (xi - xj - pi - pj) / d
                if m not in L or c > L[m]:
                    L[m] = c
    return sorted(L.items())


def hull(Ls):
    st = []
    for m, c in Ls:
        while len(st) >= 2:
            (m1, c1), (m2, c2) = st[-2], st[-1]
            if (c1 - c) / (m - m1) <= (c1 - c2) / (m2 - m1):
                st.pop()
            else:
                break
        st.append((m, c))
    return st


def minimum(E):
    H = hull(lines(E))
    best = None
    for (m1, c1), (m2, c2) in zip(H, H[1:]):
        a = (c1 - c2) / (m2 - m1)
        k = m1 * a + c1
        if best is None or k < best[1]:
            best = (a, k, (m1, c1), (m2, c2))
    a, k, l1, l2 = best
    # Farkas certificate: lam*l1 + (1-lam)*l2 is the constant k for all alpha
    if l1[0] < 0 < l2[0]:
        lam = l2[0] / (l2[0] - l1[0])
        assert lam * l1[0] + (1 - lam) * l2[0] == 0 and lam * l1[1] + (1 - lam) * l2[1] == k
    else:
        assert l1[0] == 0 or l2[0] == 0
    return dict(alpha=a, k=k, hull=H)


def alpha_range(E, k):
    lo, hi = None, None
    for m, c in lines(E):
        if m > 0:
            hi = (k - c) / m if hi is None else min(hi, (k - c) / m)
        elif m < 0:
            lo = (k - c) / m if lo is None else max(lo, (k - c) / m)
        elif c > k:
            return None
    return None if lo is not None and hi is not None and lo > hi else (lo, hi)


def kfix(E, alpha):
    return max([Fr(0)] + [(xi - xj + (ui - uj) * alpha - pi - pj) / (si + sj)
                          for i, (xi, ui, si, pi) in enumerate(E) for j, (xj, uj, sj, pj) in enumerate(E) if i != j])


def depth(E, alpha, k, window=None):
    ev = []
    for x, u, s, p in E:
        lo, hi = x + u * alpha - (s * k + p), x + u * alpha + (s * k + p)
        if window:
            lo, hi = max(lo, window[0]), min(hi, window[1])
            if lo > hi:
                continue
        ev += [(lo, 0), (hi, 1)]
    best = cur = 0
    for _, t in sorted(ev):
        cur += 1 if t == 0 else -1
        best = max(best, cur)
    return best


def extra(E, r):
    return minimum([(x, u, Fr(1), p + r * s) for x, u, s, p in E])["k"]


def joint(row, alpha, k):
    a, b, c = interval(elems_star1(row), alpha, k), interval(elems_star2(row), alpha, k), interval(elems_pair(row), alpha, k)
    ok = a[0] <= a[1] and b[0] <= b[1] and max(b[0] - a[1], c[0]) <= min(b[1] - a[0], c[1])
    return ok, [float(v) for v in a + b + c]


f8 = lambda x: None if x is None else round(float(x), 8)
R = {}
for row in PAIRS:
    E1 = elems_star1(row)
    m1 = minimum(E1)
    r = dict(n_first=len(E1), k_one=f8(kfix(E1, Fr(1))), alpha_opt=f8(m1["alpha"]), k_min=f8(m1["k"]),
             k_alpha0=f8(kfix(E1, Fr(0))), k_alpham1=f8(kfix(E1, Fr(-1))),
             drop3={a: len(E1) - depth(E1, Fr(a), Fr(3)) for a in (-1, 0, 1)},
             drop5={a: len(E1) - depth(E1, Fr(a), Fr(5)) for a in (-1, 0, 1)},
             extra3=f8(extra(E1, Fr(3))), extra5=f8(extra(E1, Fr(5))))
    rng5 = alpha_range(E1, Fr(5))
    r["alpha_range5_first"] = None if rng5 is None else [f8(rng5[0]), f8(rng5[1])]
    # negative controls on the certificate
    k_ = m1["k"]
    r["neg_k_minus_1e-6_empty"] = alpha_range(E1, k_ - Fr(1, 10**6)) is None
    lo, hi = interval(E1, m1["alpha"], k_)
    r["at_optimum_interval"] = [f8(lo), f8(hi)]
    r["neg_alpha_shift_1e-4_empty"] = all(interval(E1, m1["alpha"] + d, k_)[0] > interval(E1, m1["alpha"] + d, k_)[1]
                                         for d in (Fr(1, 10**4), -Fr(1, 10**4)))
    R[row] = r
    if row == 1641997:
        E1m = elems_star1(row, True)
        r["n_first_matched"] = len(E1m)
        r["hull_38_equals_32"] = minimum(E1m)["hull"] == m1["hull"]
        Ep = elems_pair(row)
        mp_ = minimum(Ep)
        r.update(paired_n=len(Ep) - 1, paired_k_one=f8(kfix(Ep, Fr(1))), paired_alpha_opt=f8(mp_["alpha"]),
                 paired_k_min=f8(mp_["k"]))
        for k in (3, 5):
            g = alpha_range(Ep, Fr(k))
            r[f"paired_alpha_range{k}"] = [f8(g[0]), f8(g[1])]
            g = alpha_range(elems_pair(row, gate=False), Fr(k))
            r[f"paired_alpha_range{k}_nogate"] = [f8(g[0]), f8(g[1])]
            omit = [alpha_range(Ep[:j] + Ep[j + 1:], Fr(k)) for j in range(len(Ep) - 1)]
            r[f"paired_omit_one_low{k}"] = f8(min(g[0] for g in omit))
            r[f"paired_drop{k}"] = {a: len(Ep) - 1 - depth(Ep[:-1], Fr(a), Fr(k), (-Fr(str(MB[row]['D_r'])), Fr(str(MB[row]['D_r']))))
                                    for a in (-1, 0, 1)}
        lo, hi = interval(Ep, Fr(1), Fr(3))
        r["paired_interval_a1_k3"] = [f8(lo), f8(hi)]
        E2 = elems_star2(row)
        r["star2_n"] = len(E2)
        r["star2_kmin"] = f8(kfix(E2, Fr(0)))
        r["joint_at_first_optimum"] = joint(row, m1["alpha"], m1["k"])[0]
        r["joint_k5_endpoints"] = [joint(row, rng5[0], Fr(5))[0], joint(row, rng5[1], Fr(5))[0]]
        r["joint_cases"] = {f"{a},{k}": joint(row, Fr(a), Fr(k)) for a, k in
                            (("1", "3"), ("1", "5"), ("1.2", "5"), ("1.02214", "4.7952"), ("1.02214", "4.7953"))}
        # sensitivity: drop motion allowance J and the gate D entirely
        E0 = [(x, u, s, B) for x, u, s, p in E1]
        r["k_min_without_J"] = f8(minimum(E0)["k"])
        # float negative controls: shuffled model and wrong periods
        o = ST[row]["o"]
        vv = [(float(a["radial_velocity"]), float(a["radial_velocity_error"]), float(a["obs_time_rv"])) for a in ST[row]["v1"]]
        pf = 0.5 + MB[row]["J1_r"]

        def kf(us, al=1.0):
            X = [v - al * u for (v, s, t), u in zip(vv, us)]
            return max(0.0, max((X[i] - X[j] - 2 * pf) / (vv[i][1] + vv[j][1])
                                for i in range(len(X)) for j in range(len(X)) if i != j))
        base = [float(u) for u in ST[row]["um"]]
        rnd = random.Random(20261226)
        sh = []
        for _ in range(200):
            b2 = base[:]
            rnd.shuffle(b2)
            sh.append(kf(b2))
        r["neg_shuffle_kone_min_median"] = [round(min(sh), 4), round(statistics.median(sh), 4)]
        P = float(o["period"])
        r["neg_wrong_period_kone"] = {f: round(kf([u_float(o, t, P * f) for _, _, t in vv]), 4)
                                      for f in (0.999, 0.9999, 1.0, 1.0001, 1.001)}
OUT["exact"] = R
OUT["stars"] = {row: ST[row]["info"] for row in PAIRS}
print(json.dumps(OUT, indent=1, ensure_ascii=False, default=str))
