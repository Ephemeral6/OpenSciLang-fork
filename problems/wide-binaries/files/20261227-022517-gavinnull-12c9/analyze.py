"""Independent recount of EDR3 -> DR4 u transitions for the wide-high-acc sample.
Usage: python -I analyze.py DATA_DIR REPO_ROOT OUT_DIR
Only standard library + numpy. Claude Opus 5.5 for GavinNull, CC BY 4.0."""
import csv, math, sys, collections
import numpy as np

DATA, ROOT, OUT = sys.argv[1:4]
F = ROOT + "/problems/wide-binaries/files/"
K = 4.740470463533348          # km/s per (mas/yr * kpc)
GM_AU = 132712440018.0 * 1e9 / 149597870700.0 / 1e6   # (km/s)^2 * au / Msun
T12, TS2 = 1.2, math.sqrt(2)


def rd(p):
    return list(csv.DictReader(open(p, newline="")))


def num(x):
    return float(x) if x not in ("", None) else float("nan")


sample = rd(F + "wide-orbit-feasibility/sample.csv")
ref = {r["row1"]: r for r in rd(F + "wide-high-acc/pairs.csv")}
auth = {r["row1"]: r for r in rd(F + "wide-dr4-paired/pairs.csv")}
cone = rd(DATA + "/cone.csv")
neigh = rd(DATA + "/neigh.csv")
gsrc = {r["source_id"]: r for r in rd(DATA + "/gsrc.csv")}
nss = collections.defaultdict(list)
for t in ("nss_acceleration_astro", "nss_two_body_orbit", "nss_multiple_orbits"):
    try:
        for r in rd(DATA + "/%s.csv" % t):
            r["table"] = t
            nss[r["source_id"]].append(r)
    except FileNotFoundError:
        pass
agis = collections.defaultdict(list)
for r in rd(DATA + "/agis.csv"):
    agis[r["source_id"]].append(r)

old = {}
for r in sample:
    for k in "12":
        old[r["source_id" + k]] = dict(ra=num(r["ra" + k]), dec=num(r["dec" + k]), pmra=num(r["pmra" + k]),
                                        pmdec=num(r["pmdec" + k]), G=num(r["phot_g_mean_mag" + k]))
log = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    log.append(s)


# ---------- matching ----------
# (1) official: unique probable_match=true per old source, new id not claimed by 2 sample sources
pm_true = collections.defaultdict(list)
for r in neigh:
    if r["probable_match"] == "true":
        pm_true[r["dr3_source_id"]].append(r["source_id"])
official = {k: v[0] for k, v in pm_true.items() if len(v) == 1 and k in old}
cnt = collections.Counter(official.values())
official = {k: v for k, v in official.items() if cnt[v] == 1}
say("neighbourhood rows", len(neigh), "official unique matches", len(official), "of", len(old))

# (2) own positional match: nearest DR4 source to DR3 position propagated to J2017.5, |dG|<0.5
cand = collections.defaultdict(list)
for r in cone:
    cand[r["dr3_id"]].append((num(r["d_mas"]), r["source_id"], num(r["phot_g_mean_mag"])))
pos, dists, second = {}, [], []
for k, o in old.items():
    c = sorted(x for x in cand.get(k, []) if abs(x[2] - o["G"]) < 0.5 or math.isnan(x[2]))
    if c and c[0][0] < 100.0:
        pos[k] = c[0][1]
        dists.append(c[0][0])
        allc = sorted(x[0] for x in cand.get(k, []) if x[1] != c[0][1])
        if allc:
            second.append(allc[0])
cnt = collections.Counter(pos.values())
dup = {v for v, n in cnt.items() if n > 1}
pos = {k: v for k, v in pos.items() if v not in dup}
say("positional matches", len(pos), "max match distance mas %.3f" % max(dists),
    "nearest other candidate mas %.1f" % (min(second) if second else float("nan")), "dups", len(dup))
agree = sum(official.get(k) == v for k, v in pos.items())
say("official & positional agree", agree, "official-only", len(set(official) - set(pos)),
    "positional-only", len(set(pos) - set(official)),
    "disagree", sum(1 for k in official if k in pos and official[k] != pos[k]))
say("positional ids numerically changed", sum(k != v for k, v in pos.items()))

# ---------- motions ----------
def finite(*xs):
    return all(not math.isnan(x) for x in xs)


filled_from = collections.Counter()


def motion(nid):
    """(ra, dec, pmra, pmdec, how). gaia_source if finite, else a unique NSS solution consistent with it."""
    g = gsrc[nid]
    ra, de, a, d = num(g["ra"]), num(g["dec"]), num(g["pmra"]), num(g["pmdec"])
    if finite(a, d):
        return ra, de, a, d, "gaia_source"
    origin = g["astrometry_origin"]
    sols = [s for s in nss.get(nid, []) if finite(num(s["pmra"]), num(s["pmdec"]))]
    # keep solutions whose table / type is named by astrometry_origin and whose position equals gaia_source
    # ESA DR4 known issues (MissingPMParallax): JerkColour in nss_acceleration_astro,
    # OrbitalPoorlyConstrained or AstroSpectroSB2 in nss_two_body_orbit, table = astrometry_origin
    esa = {"nss_acceleration_astro": ("JerkColour",),
           "nss_two_body_orbit": ("OrbitalPoorlyConstrained", "AstroSpectroSB2")}
    ok = [s for s in sols if s["table"] == origin and s["solution_type"] in esa.get(origin, ())
          and abs(num(s["dec"]) - de) * 3.6e6 < 1e-3
          and abs((num(s["ra"]) - ra) * math.cos(math.radians(de))) * 3.6e6 < 1e-3]
    if len(ok) == 1:
        filled_from[(origin, ok[0]["solution_type"])] += 1
        return ra, de, num(ok[0]["pmra"]), num(ok[0]["pmdec"]), "nss"
    filled_from[(origin, "unresolved:%d/%d" % (len(ok), len(sols)))] += 1
    return ra, de, float("nan"), float("nan"), "none"


def agis_motion(nid):
    rows = [r for r in agis.get(nid, []) if finite(num(r["pmra"]), num(r["pmdec"]))]
    if len(rows) != 1:
        return None
    r = rows[0]
    return num(r["ra"]), num(r["dec"]), num(r["pmra"]), num(r["pmdec"])


def unit(ra, de):
    a, d = math.radians(ra), math.radians(de)
    return np.array([math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d)])


def tvec(ra, de, pa, pd):
    a, d = math.radians(ra), math.radians(de)
    e = np.array([-math.sin(a), math.cos(a), 0.0])
    n = np.array([-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d)])
    return pa * e + pd * n


def dmu(s1, s2):
    """|relative proper motion|: 3-D difference of tangential vectors projected on the plane normal to the midpoint."""
    m = unit(s1[0], s1[1]) + unit(s2[0], s2[1])
    m /= np.linalg.norm(m)
    v = tvec(*s1[:4]) - tvec(*s2[:4])
    v -= m * v.dot(m)
    return float(np.linalg.norm(v))


# ---------- per pair ----------
rows = []
how = collections.Counter()
for r in sample:
    i = r["row1"]
    q = ref[i]
    a, b = r["source_id1"], r["source_id2"]
    d_kpc = float(q["d_pc"]) / 1000.0
    M = float(q["m1"]) + float(q["m2"])
    vc = math.sqrt(GM_AU * M / float(q["s_au"]))
    scale = K * d_kpc / vc
    o1, o2 = old[a], old[b]
    u_old = scale * dmu((o1["ra"], o1["dec"], o1["pmra"], o1["pmdec"]), (o2["ra"], o2["dec"], o2["pmra"], o2["pmdec"]))
    out = dict(row1=i, bin=q["bin_au"], vc_err=abs(vc - float(q["vc_kms"])), u_old=u_old,
               u_old_ref=float(q["u"]), dec1=o1["dec"], ra1=o1["ra"])
    off = a in official and b in official
    m1, m2 = pos.get(a), pos.get(b)
    out["official"] = off
    out["matched"] = m1 is not None and m2 is not None and m1 != m2
    u_new = u_ag = float("nan")
    direct = False
    if out["matched"]:
        s1, s2 = motion(m1), motion(m2)
        how[(s1[4], s2[4])] += 1
        if finite(s1[2], s2[2]):
            u_new = scale * dmu(s1, s2)
        direct = off and official[a] == m1 and official[b] == m2 and s1[4] == s2[4] == "gaia_source"
        g1, g2 = agis_motion(m1), agis_motion(m2)
        if g1 and g2:
            u_ag = scale * dmu(g1, g2)
        out["unrel"] = gsrc[m1]["unreliable_astrometry"] + "/" + gsrc[m2]["unreliable_astrometry"]
    out.update(u_new=u_new, u_agis=u_ag, direct=direct)
    rows.append(out)
say("motion sources per pair", dict(how))
say("NSS fill detail", dict(filled_from))
say("max |vc - vc_ref| km/s %.2e" % max(x["vc_err"] for x in rows))
say("max |u_old(own, EDR3 pm) - u_ref| %.2e" % max(abs(x["u_old"] - x["u_old_ref"]) for x in rows))

BINS = ["250-500", "500-1000", "1000-1500"]


def table(sel, label, col="u_new"):
    res = []
    for b in BINS + ["all"]:
        S = [x for x in rows if sel(x) and (b == "all" or x["bin"] == b) and not math.isnan(x[col])]
        for t, tn in ((T12, "1.2"), (TS2, "sqrt2")):
            o = sum(x["u_old"] > t for x in S)
            n = sum(x[col] > t for x in S)
            up = sum(x["u_old"] <= t < x[col] for x in S)
            dn = sum(x[col] <= t < x["u_old"] for x in S)
            res.append(dict(sample=label, col=col, bin=b, thr=tn, n=len(S), old=o, new=n, keep=o - dn, down=dn,
                            up=up, med_old=float(np.median([x["u_old"] for x in S])),
                            med_new=float(np.median([x[col] for x in S])),
                            p2=binom2(dn, up)))
    return res


def binom2(k1, k2):
    n = k1 + k2
    if n == 0:
        return 1.0
    k = min(k1, k2)
    p = sum(math.comb(n, j) for j in range(k + 1)) / 2 ** n
    return min(1.0, 2 * p)


res = []
res += table(lambda x: True, "all-EDR3", "u_old")
res += table(lambda x: x["direct"], "direct")
res += table(lambda x: x["matched"], "full")
res += table(lambda x: x["matched"], "full-agis", "u_agis")
res += table(lambda x: x["matched"] and x.get("unrel") == "false/false", "full-reliable")
for r in res:
    if r["thr"] == "1.2" or r["bin"] == "all":
        say("%-13s %-8s %-9s thr=%-5s n=%4d old=%3d new=%3d keep=%3d down=%2d up=%2d med %.5f->%.5f p2=%.4g" % (
            r["sample"], r["col"], r["bin"], r["thr"], r["n"], r["old"], r["new"], r["keep"], r["down"], r["up"],
            r["med_old"], r["med_new"], r["p2"]))

# ---------- every threshold in [1,2] (exact: counts are step functions with jumps only at data values) ----------
for label, sel in (("direct", lambda x: x["direct"]), ("full", lambda x: x["matched"])):
    S = [x for x in rows if sel(x) and not math.isnan(x["u_new"])]
    uo = np.sort([x["u_old"] for x in S])
    un = np.sort([x["u_new"] for x in S])
    pts = sorted({1.0, 2.0} | {v for v in np.concatenate([uo, un]) if 1.0 <= v <= 2.0})
    # test at every jump point and at every midpoint between consecutive jumps (counts constant in between)
    tests = pts + [(p + q) / 2 for p, q in zip(pts, pts[1:])]
    diffs = [int(np.sum(un > t) - np.sum(uo > t)) for t in tests]
    say("threshold scan %s: new-old over all t in [1,2]: min %d max %d (%d test points)" % (
        label, min(diffs), max(diffs), len(tests)))

# ---------- sector bootstrap (own, seed 1) ----------
def sector(x):
    i = int((x["ra1"] % 360) // 30)
    j = int(math.floor(3 * (1 + math.sin(math.radians(x["dec1"])))))
    return i + 12 * min(max(j, 0), 5)


rng = np.random.default_rng(1)
for label, sel in (("direct", lambda x: x["direct"]), ("full", lambda x: x["matched"])):
    S = [x for x in rows if sel(x) and not math.isnan(x["u_new"])]
    sec = np.array([sector(x) for x in S])
    keys = np.unique(sec)
    o = np.array([x["u_old"] > T12 for x in S], float)
    n = np.array([x["u_new"] > T12 for x in S], float)
    by = {k: (o[sec == k].sum(), n[sec == k].sum(), (sec == k).sum()) for k in keys}
    arr = np.array([by[k] for k in keys])
    draws = []
    for _ in range(5000):
        pick = arr[rng.integers(0, len(keys), len(keys))].sum(0)
        draws.append(100 * (pick[1] - pick[0]) / pick[2])
    lo, hi = np.percentile(draws, [2.5, 97.5])
    say("sector bootstrap %s: diff %.3f pp, 95%% [%.3f, %.3f]" % (
        label, 100 * (n.sum() - o.sum()) / len(S), lo, hi))

# ---------- controls ----------
# positive: EDR3 pm through the same DR4 code path recovers 147 exactly (done above as u_old vs ref)
say("control: u_old>1.2 recomputed", sum(x["u_old"] > T12 for x in rows), "(record 147)")
# negative 1: a wrong match (each star 2 replaced by its DR4 positional neighbour of the *next* pair) must
# destroy the agreement, showing the pipeline is sensitive to the identification
ok_pairs = [r for r in sample if r["source_id1"] in pos and r["source_id2"] in pos]
bad = 0
for j, r in enumerate(ok_pairs):
    s1 = motion(pos[r["source_id1"]])
    s2 = motion(pos[ok_pairs[(j + 1) % len(ok_pairs)]["source_id2"]])
    q = ref[r["row1"]]
    sc = K * float(q["d_pc"]) / 1000 / math.sqrt(GM_AU * (float(q["m1"]) + float(q["m2"])) / float(q["s_au"]))
    if finite(s1[2], s2[2]):
        bad += sc * abs(np.hypot(s1[2] - s2[2], s1[3] - s2[3])) > T12
say("control: mismatched star 2 -> u>1.2 count", bad, "of", len(ok_pairs))
# negative 2: perturb every DR4 pm by +0.5 mas/yr in pmra of star 1 only
pert = []
for r in sample:
    a, b = r["source_id1"], r["source_id2"]
    if a in pos and b in pos:
        s1, s2 = motion(pos[a]), motion(pos[b])
        if finite(s1[2], s2[2]):
            q = ref[r["row1"]]
            sc = K * float(q["d_pc"]) / 1000 / math.sqrt(GM_AU * (float(q["m1"]) + float(q["m2"])) / float(q["s_au"]))
            pert.append(sc * dmu((s1[0], s1[1], s1[2] + 0.5, s1[3]), s2))
say("control: star-1 pmra +0.5 mas/yr -> full-sample u>1.2 count", sum(u > T12 for u in pert))

# ---------- compare with author per row ----------
diff_new, mis = [], 0
for x in rows:
    a = auth[x["row1"]]
    if not math.isnan(x["u_new"]):
        diff_new.append(abs(x["u_new"] - float(a["u_new"])))
    if x["direct"] != (a["stage"] == "direct"):
        mis += 1
say("vs author: max |u_new diff| %.2e over %d pairs; stage(direct) disagreements %d" % (
    max(diff_new), len(diff_new), mis))
say("author pairs.csv counts: u_old>1.2 %d, u_new>1.2 %d, direct %d (old %d new %d)" % (
    sum(float(a["u_old"]) > T12 for a in auth.values()), sum(float(a["u_new"]) > T12 for a in auth.values()),
    sum(a["stage"] == "direct" for a in auth.values()),
    sum(float(a["u_old"]) > T12 for a in auth.values() if a["stage"] == "direct"),
    sum(float(a["u_new"]) > T12 for a in auth.values() if a["stage"] == "direct")))

with open(OUT + "/summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, list(res[0].keys()), lineterminator="\n")
    w.writeheader()
    for r in res:
        w.writerow({k: ("%.6g" % v if isinstance(v, float) else v) for k, v in r.items()})
open(OUT + "/log.txt", "w").write("\n".join(log) + "\n")

# ---------- size of transitions vs EDR3 u error (sigma_u from wide-high-acc) ----------
for kind in ("down", "up"):
    S = [x for x in rows if not math.isnan(x["u_new"]) and
         ((x["u_old"] > T12 >= x["u_new"]) if kind == "down" else (x["u_new"] > T12 >= x["u_old"]))]
    z = [abs(x["u_new"] - x["u_old"]) / float(ref[x["row1"]]["sigma_u"]) for x in S]
    say("full %s transitions %d: |du|/sigma_u(EDR3) median %.2f, <2: %d, >5: %d" % (
        kind, len(S), float(np.median(z)), sum(v < 2 for v in z), sum(v > 5 for v in z)))
allz = [abs(x["u_new"] - x["u_old"]) / float(ref[x["row1"]]["sigma_u"]) for x in rows if not math.isnan(x["u_new"])]
say("all pairs |du|/sigma_u(EDR3): median %.2f, fraction >3: %.3f" % (float(np.median(allz)), np.mean(np.array(allz) > 3)))
open(OUT + "/log.txt", "w").write("\n".join(log) + "\n")
