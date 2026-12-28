"""Recompute table means / SDs from individually listed values (elastic-table-means-sample).

Usage:  python -I recheck.py values.csv summaries.csv
Python 3.9+, standard library only.

Rule (from the question): each printed input carries +-0.5 of its last digit,
the printed summary carries +-0.5 of its last digit.
  mean : consistent if [mean(lo), mean(hi)] overlaps [r - u/2, r + u/2]
  sd   : achievable SD range over the input box (min by KKT clipping, max over
         box vertices) is compared with the reported interval, separately for
         the sample (n-1) and population (n) definitions.
"""
import csv, sys, itertools, math
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction as F
from collections import defaultdict


def ulp(s):
    d = Decimal(s)
    return F(1, 10 ** max(0, -d.as_tuple().exponent))


def fr(s):
    return F(Decimal(s))


def box(vals):
    return [(fr(v) - ulp(v) / 2, fr(v) + ulp(v) / 2) for v in vals]


def mean_interval(vals):
    b = box(vals)
    n = len(b)
    return sum(l for l, _ in b) / n, sum(h for _, h in b) / n


def overlaps(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def rep_interval(r):
    return fr(r) - ulp(r) / 2, fr(r) + ulp(r) / 2


def var(xs, ddof):
    n = len(xs)
    m = sum(xs) / n
    return sum((x - m) ** 2 for x in xs) / (n - ddof)


def sd_range(vals, ddof):
    b = box(vals)
    # minimum: x_i = clip(c) with c = mean(x); g(c) = mean(clip(c)) - c is non-increasing
    lo_c, hi_c = min(l for l, _ in b), max(h for _, h in b)
    for _ in range(200):
        c = (lo_c + hi_c) / 2
        g = sum(min(max(c, l), h) for l, h in b) / len(b) - c
        if g > 0:
            lo_c = c
        else:
            hi_c = c
        lo_c, hi_c = F(float(lo_c)), F(float(hi_c))
    c = (lo_c + hi_c) / 2
    vmin = var([min(max(c, l), h) for l, h in b], ddof)
    fb = [(float(l), float(h)) for l, h in b]
    vmax = max(var(list(p), ddof) for p in itertools.product(*fb))  # convex -> vertex (n <= 12 here)
    return math.sqrt(vmin), math.sqrt(vmax)


def round_print(x, r):
    """Round half-up (away from zero) to the decimals of r; Fractions are rounded exactly."""
    e = Decimal(r).as_tuple().exponent
    if isinstance(x, F):
        y = abs(x) * F(10) ** -e
        k = math.floor(y + F(1, 2))
        return str((Decimal(k) * Decimal(1).scaleb(e)).copy_sign(Decimal(x.numerator or 1)))
    q = Decimal(1).scaleb(e)
    return str(Decimal(float(x)).quantize(q, rounding=ROUND_HALF_UP)) if x == x else "nan"


def judge_mean(vals, r):
    mi = mean_interval(vals)
    return overlaps(mi, rep_interval(r)), mi


def judge_sd(vals, r):
    ri = rep_interval(r)
    s = sd_range(vals, 1)
    p = sd_range(vals, 0)
    ok_s = s[0] <= float(ri[1]) and float(ri[0]) <= s[1]
    ok_p = p[0] <= float(ri[1]) and float(ri[0]) <= p[1]
    if ok_s and ok_p:
        v = "UNDECIDABLE (sample and population SD both fit)"
    elif ok_s:
        v = "MATCH (sample SD, n-1)"
    elif ok_p:
        v = "MATCH (population SD, n)"
    else:
        v = "MISMATCH"
    return v, s, p


def alternatives_mean(items, vals, r):
    """Explanations tried for a mean mismatch."""
    out = []
    ri = rep_interval(r)
    n = len(vals)
    xs = [fr(v) for v in vals]
    # subsets (exclusion of specimens)
    subs = []
    for k in range(n - 1, 0, -1):
        for idx in itertools.combinations(range(n), k):
            if overlaps(mean_interval([vals[i] for i in idx]), ri):
                subs.append(tuple(items[i] for i in idx))
    out.append(("consistent subsets", subs))
    srt = sorted(xs)
    med = srt[n // 2] if n % 2 else (srt[n // 2 - 1] + srt[n // 2]) / 2
    out.append(("median", round_print(med, r)))
    mi = mean_interval(vals)
    out.append(("truncation instead of rounding", overlaps(mi, (fr(r), fr(r) + ulp(r)))))
    out.append(("sum/(n-1)", round_print(sum(xs) / (n - 1), r)))
    # single-digit substitution / adjacent transposition in one input
    hits = []
    for i, v in enumerate(vals):
        for cand in typo_variants(v):
            w = list(vals); w[i] = cand
            if overlaps(mean_interval(w), ri):
                hits.append("%s:%s->%s" % (items[i], v, cand))
    out.append(("one-digit typo in an input", hits))
    # typo in the reported value itself
    hits = [c for c in typo_variants(r) if overlaps(mean_interval(vals), rep_interval(c))]
    out.append(("one-digit typo in reported value", hits))
    return out


def typo_variants(s):
    res = set()
    pos = [i for i, ch in enumerate(s) if ch.isdigit()]
    for i in pos:
        for d in "0123456789":
            if d != s[i]:
                res.add(s[:i] + d + s[i + 1:])
    for a, b in zip(pos, pos[1:]):
        if b == a + 1 and s[a] != s[b]:
            res.add(s[:a] + s[b] + s[a] + s[b + 1:])
    return sorted(res)


def interval_diff_pct(t, p):
    """|t-p|/t*100 range over the rounding box of the two printed inputs."""
    (tl, th), (pl, ph) = box([t, p])
    vals = [abs(a - b) / a * 100 for a in (tl, th) for b in (pl, ph)]
    lo = 0 if (tl - ph) * (th - pl) <= 0 else min(vals)
    return lo, max(vals)


def main(vfile, sfile):
    V = defaultdict(list)
    for row in csv.DictReader(open(vfile, encoding="utf-8")):
        V[(row["paper"], row["table"], row["group"], row["quantity"])].append((row["item"], row["value"]))
    counts = defaultdict(lambda: defaultdict(int))
    mism = []
    for row in csv.DictReader(open(sfile, encoding="utf-8")):
        key = (row["paper"], row["table"], row["group"], row["quantity"])
        items = [i for i, _ in V[key]]
        vals = [v for _, v in V[key]]
        r = row["reported"]
        xs = [fr(v) for v in vals]
        n = len(xs)
        if row["stat"] == "mean":
            ok, mi = judge_mean(vals, r)
            verdict = "MATCH" if ok else "MISMATCH"
            print("%-18s %-3s %-22s %-15s mean n=%d reported %-8s recomputed %.4f  range [%.4f, %.4f]  -> %s"
                  % (key + (n, r, float(sum(xs) / n), float(mi[0]), float(mi[1]), verdict)))
        else:
            verdict, s, p = judge_sd(vals, r)
            print("%-18s %-3s %-22s %-15s sd   n=%d reported %-8s sample %.4f [%.4f, %.4f] population %.4f [%.4f, %.4f] -> %s"
                  % (key + (n, r, math.sqrt(var(xs, 1)), s[0], s[1], math.sqrt(var(xs, 0)), p[0], p[1], verdict)))
            print("%-80s printed values taken as exact: sample SD rounds to %s, population SD rounds to %s"
                  % ("", round_print(math.sqrt(var(xs, 1)), r), round_print(math.sqrt(var(xs, 0)), r)))
        counts[row["paper"]][verdict.split(" ")[0]] += 1
        if verdict == "MISMATCH" and row["stat"] == "mean":
            mism.append((key, items, vals, r))
    print("\nTally per paper:")
    for p, c in counts.items():
        print("  ", p, dict(c))
    group_subsets(V, sfile)
    text_ratios(V, sfile)
    print("\nExplanations tried for mean mismatches:")
    for key, items, vals, r in mism:
        print("  ", key, "reported", r)
        for name, res in alternatives_mean(items, vals, r):
            print("       %-34s %s" % (name, res))
    return V


def group_subsets(V, sfile):
    """For tables whose groups share specimens across columns: which specimen subset
    reproduces every mean of the group (loose rule), and how many with strict rounding."""
    G = defaultdict(list)
    for row in csv.DictReader(open(sfile, encoding="utf-8")):
        if row["stat"] == "mean" and row["paper"] == "app152111347":
            G[(row["paper"], row["table"], row["group"])].append((row["quantity"], row["reported"]))
    print("\nSpecimen-subset test per group (app152111347 T5): loose = +-0.5 digit rule, strict = round-half-up of printed values")
    for g, rows in G.items():
        items = [i for i, _ in V[g + (rows[0][0],)]]
        for k in range(len(items), 0, -1):
            for idx in itertools.combinations(range(len(items)), k):
                loose = strict = 0
                for q, r in rows:
                    vals = [V[g + (q,)][i][1] for i in idx]
                    loose += overlaps(mean_interval(vals), rep_interval(r))
                    strict += round_print(sum(fr(v) for v in vals) / len(vals), r) == r
                print("   %-4s subset %-24s loose %2d/%d  strict %2d/%d" % (g[2], ",".join(items[i] for i in idx), loose, len(rows), strict, len(rows)))


def text_ratios(V, sfile):
    """app152111347 text: 'cracking load ... 15-30% higher', 'yield load ... 17-37% higher',
    'maximum load ... 6-26% higher' than RS. Compare printed averages with 3-specimen means."""
    rep = {}
    for row in csv.DictReader(open(sfile, encoding="utf-8")):
        if row["paper"] == "app152111347":
            rep[(row["group"], row["quantity"])] = fr(row["reported"])
    print("\napp152111347 text percentages (increase over RS), printed averages vs 3-specimen means:")
    for q in ("Pcr_kN", "Py_kN", "Pu_kN"):
        m3 = {g: sum(fr(v) for _, v in V[("app152111347", "T5", g, q)]) / 3 for g in ("RS", "S-1", "S-2", "S-3")}
        a = ["%.1f%%" % float((rep[(g, q)] / rep[("RS", q)] - 1) * 100) for g in ("S-1", "S-2", "S-3")]
        b = ["%.1f%%" % float((m3[g] / m3["RS"] - 1) * 100) for g in ("S-1", "S-2", "S-3")]
        print("   %-7s printed averages: %s   3-specimen means: %s" % (q, ", ".join(a), ", ".join(b)))


def derived_checks(V):
    print("\nDerived per-item values (not summary statistics; interval arithmetic on printed inputs):")
    bad = 0; tot = 0
    # buildings13051117 T5: Difference (%) = |traditional - proposed| / traditional * 100
    for sp in ("Specimen1", "Specimen2"):
        t = dict(V[("buildings13051117", "T5", "traditional_" + sp, "frequency_Hz")])
        p = dict(V[("buildings13051117", "T5", "proposed_" + sp, "frequency_Hz")])
        d = dict(V[("buildings13051117", "T5", "difference_" + sp, "difference_pct")])
        for run in sorted(d):
            lo, hi = interval_diff_pct(t[run], p[run])
            ok = overlaps((lo, hi), rep_interval(d[run]))
            tot += 1; bad += not ok
            print("   buildings T5 %s %s: |%s-%s|/%s = %.3f%% printed %s -> %s"
                  % (sp, run, t[run], p[run], t[run], float(abs(fr(t[run]) - fr(p[run])) / fr(t[run]) * 100), d[run], "MATCH" if ok else "MISMATCH"))
        # alternative definition for the 'Average' cell: difference of the two means
        tm = sum(fr(x) for x in t.values()) / 7
        pm = sum(fr(x) for x in p.values()) / 7
        print("   buildings T5 %s: difference of the 7-run means = %.3f%%; mean of signed differences = %.3f%%"
              % (sp, float(abs(tm - pm) / tm * 100), float(sum((fr(t[k]) - fr(p[k])) / fr(t[k]) * 100 for k in t) / 7)))
    # s22093425 S4 / S6: adhesive = overall - release paper - substrate ; total - glass - PI
    for tab, grp, a, b, c in (("S4", "3M", "overall_mm", "release_paper_mm", "substrate_mm"),
                              ("S6", "Loctite401", "total_mm", "glass_mm", "PI_mm")):
        A = V[("s22093425", tab, grp, a)]; B = dict(V[("s22093425", tab, grp, b)]); C = dict(V[("s22093425", tab, grp, c)])
        D = dict(V[("s22093425", tab, grp, "adhesive_mm")])
        for it, av in A:
            (al, ah), (bl, bh), (cl, ch) = box([av, B[it], C[it]])
            ok = overlaps((al - bh - ch, ah - bl - cl), rep_interval(D[it]))
            tot += 1; bad += not ok
            print("   sensors %s %s: %s-%s-%s = %s printed %s -> %s" % (tab, it, av, B[it], C[it],
                  float(fr(av) - fr(B[it]) - fr(C[it])), D[it], "MATCH" if ok else "MISMATCH"))
    print("   derived values checked: %d, mismatches: %d" % (tot, bad))


def controls():
    import random
    print("\nControls:")
    rng = random.Random(20261228)
    xs = ["%.2f" % rng.gauss(30, 2) for _ in range(5)]
    fx = [fr(x) for x in xs]
    m = round_print(sum(fx) / 5, "0.00")
    s_samp = round_print(math.sqrt(var(fx, 1)), "0.00")
    s_pop = round_print(math.sqrt(var(fx, 0)), "0.00")
    print("   constructed values", xs, "mean", m, "sample SD", s_samp, "population SD", s_pop)
    print("   constructed mean        ->", "MATCH" if judge_mean(xs, m)[0] else "MISMATCH", "(expected MATCH)")
    print("   constructed sample SD   ->", judge_sd(xs, s_samp)[0], "(expected MATCH (sample SD, n-1))")
    print("   constructed pop. SD     ->", judge_sd(xs, s_pop)[0], "(expected MATCH (population SD, n))")
    bad = str(Decimal(m) + Decimal("0.05"))
    print("   mean + 0.05 injected    ->", "MATCH" if judge_mean(xs, bad)[0] else "MISMATCH", "(expected MISMATCH)")
    ys = ["10", "11"] * 6
    print("   12 values of 10/11, SD reported 0.5 ->", judge_sd(ys, "0.5")[0], "(expected UNDECIDABLE)")


if __name__ == "__main__":
    print("Python", sys.version.split()[0])
    V = main(sys.argv[1], sys.argv[2])
    derived_checks(V)
    controls()
