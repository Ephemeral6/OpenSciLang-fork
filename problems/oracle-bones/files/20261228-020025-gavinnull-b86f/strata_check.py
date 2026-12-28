#!/usr/bin/env python3
"""Independent re-check of record 20261226-133417-gavinnull-443b (and its verification eea5).

Usage: python3 strata_check.py REPO_ROOT SEEDS OUT.json
  REPO_ROOT  checkout of OpenSciLang (uses problems/oracle-bones/tools/reliability.py and data/corpus.json)
  SEEDS      comma-separated labels for independent balanced/control redraws, e.g. a,b,c
Standard library only. Written from scratch; does not use period.py.
"""
import json, math, random, sys
from collections import Counter, defaultdict
from pathlib import Path

root = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(root / "problems/oracle-bones/tools"))
sys.path.insert(0, str(root / "tools"))
import reliability as R
from usage import corpus

SEEDS = sys.argv[2].split(",")
OUT = sys.argv[3]
SIZES = (1, 2, 4, 8)


def stratum(piece):
    """Heji volume ranges per CiNii BN05177578 as quoted in 443b; HD separate."""
    if piece.startswith("HD"):
        return "HD"
    assert piece.startswith("H") and piece[1:].isdigit(), piece
    n = int(piece[1:])
    for hi, s in ((19753, "P1"), (22536, "P1fu"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")):
        if n <= hi:
            return s
    return "beyond"


def era(s):
    return "P1" if s == "P1fu" else s


def make_rows(rng, occ, size, n=R.QUESTIONS):
    """Same random calls as reliability.make, but also returns the row tuples (with piece ids)."""
    pool = sorted(c for c, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
    out = []
    while len(out) < n:
        for ch in rng.sample(pool, len(pool))[:n - len(out)]:
            own = rng.sample(occ[ch], 2 * size)
            groups, taken = [own[size:]], list(own)
            for other in rng.sample(pool, len(pool)):
                if len(groups) == 5:
                    break
                got = R.pick(rng, occ[other], size, taken) if other != ch else []
                if got:
                    groups.append(got)
                    taken += got
            order = rng.sample(range(5), 5)
            out.append(dict(ch=ch, stem=own[:size], correct=own[size:], groups=groups, order=order))
    return out, pool


def show(rows):
    return [[line, line.index("◎")] for _, line, _ in rows]


def question(stem, groups_in_order):
    return {"given": show(stem), "choices": [show(g) for g in groups_in_order]}


def strata_only(stem, choices):
    """Expected score of picking the choice whose stratum-count vector is most cosine-similar to the stem's."""
    def vec(rows):
        return Counter(stratum(p) for p, _, _ in rows)
    a = vec(stem)
    def cos(b):
        dot = sum(a[k] * b[k] for k in a)
        return dot / math.sqrt(sum(v * v for v in a.values()) * sum(v * v for v in b.values()))
    s = [cos(vec(c)) for c in choices]
    best = [i for i, v in enumerate(s) if abs(v - max(s)) < 1e-12]
    return best


def boot(items, reps=2000, seed="boot"):
    """items: list of (cluster, numer, denom) or (cluster, a, b, denom) aggregated per cluster.
    Returns 95% percentile interval of sum(numer)/sum(denom) over cluster resamples."""
    rng = random.Random(seed)
    keys = list(items)
    vals = []
    for _ in range(reps):
        tot = [0.0, 0.0]
        for _ in keys:
            k = keys[rng.randrange(len(keys))]
            tot[0] += items[k][0]
            tot[1] += items[k][1]
        vals.append(tot[0] / tot[1] if tot[1] else float("nan"))
    vals.sort()
    return vals[int(0.025 * reps)], vals[int(0.975 * reps) - 1]


def balanced_groups(rng, occ, pool, ch, need, taken):
    """4 distractor groups from other characters, each with exactly the stratum composition `need`."""
    taken = list(taken)
    groups = []
    for other in rng.sample(pool, len(pool)):
        if len(groups) == 4:
            break
        if other == ch:
            continue
        left = Counter(need)
        got = []
        for row in rng.sample(occ[other], len(occ[other])):
            s = stratum(row[0])
            if left[s] <= 0:
                continue
            if any(row[0] == o[0] or R.alike(row[2], o[2]) for o in taken + got):
                continue
            got.append(row)
            left[s] -= 1
            if sum(left.values()) == 0:
                break
        if sum(left.values()) == 0:
            groups.append(got)
            taken += got
    return groups if len(groups) == 4 else None


def control_groups(rng, occ, pool, ch, size, taken):
    taken = list(taken)
    groups = []
    for other in rng.sample(pool, len(pool)):
        if len(groups) == 4:
            break
        got = R.pick(rng, occ[other], size, taken) if other != ch else []
        if got:
            groups.append(got)
            taken += got
    return groups if len(groups) == 4 else None


def main():
    result = {}
    pieces = corpus()
    cnt = Counter(stratum(p) for p, _ in pieces)
    result["pieces"] = dict(cnt)
    result["pieces_total"] = len(pieces)

    cells = {}
    for d in (True, False):
        occ = R.examples(d)
        for size in SIZES:
            key = f"{'dec' if d else 'und'}-{size}"
            recs = []
            for number in (1, 2):
                rows, pool = make_rows(random.Random(f"{number}-{size}-{d}"), occ, size)
                qs, ans, _ = R.make(random.Random(f"{number}-{size}-{d}"), occ, size)
                mine = [question(r["stem"], [r["groups"][k] for k in r["order"]]) for r in rows]
                assert mine == qs and [r["order"].index(0) for r in rows] == ans, key
                for r, q, a in zip(rows, qs, ans):
                    st_stem = {stratum(p) for p, _, _ in r["stem"]}
                    st_cor = {stratum(p) for p, _, _ in r["correct"]}
                    best = strata_only(r["stem"], [r["groups"][k] for k in r["order"]])
                    recs.append(dict(set=number, ch=r["ch"], ok=R.combined(q) == a, shared=bool(st_stem & st_cor),
                                     era_eligible=not any(stratum(p) == "HD" for p, _, _ in r["stem"] + r["correct"]),
                                     era_shared=bool({era(s) for s in st_stem} & {era(s) for s in st_cor}),
                                     all_no_hd=not any(stratum(p) == "HD" for g in r["groups"] + [r["stem"]] for p, _, _ in g),
                                     strata_only=(a in best) / len(best),
                                     combo="+".join(sorted(st_stem | st_cor)) if not (st_stem & st_cor) else "",
                                     row=r))
            cells[key] = (occ, pool, recs)
            c = dict(n=len(recs), right=sum(x["ok"] for x in recs), strata_only=round(sum(x["strata_only"] for x in recs), 1),
                     pool=len(pool),
                     per_set=[sum(x["ok"] for x in recs if x["set"] == s) for s in (1, 2)])
            for lab, f in (("shared", lambda x: x["shared"]), ("cross", lambda x: not x["shared"]),
                           ("cross_era", lambda x: x["era_eligible"] and not x["era_shared"]),
                           ("cross_era_no_hd", lambda x: x["era_eligible"] and not x["era_shared"] and x["all_no_hd"])):
                sub = [x for x in recs if f(x)]
                c[lab] = dict(n=len(sub), right=sum(x["ok"] for x in sub), chars=len({x["ch"] for x in sub}))
                if lab != "shared" and sub:
                    agg = defaultdict(lambda: [0, 0])
                    for x in sub:
                        agg[x["ch"]][0] += x["ok"]
                        agg[x["ch"]][1] += 1
                    lo, hi = boot(dict(agg), seed=f"b-{key}-{lab}")
                    c[lab]["ci"] = [round(100 * lo, 1), round(100 * hi, 1)]
            if key == "und-1":
                c["cross_combos"] = Counter(x["combo"] for x in recs if not x["shared"]).most_common(5)
            result[key] = c
            print(key, json.dumps({k: v for k, v in c.items()}, ensure_ascii=False), flush=True)

    # balanced vs control, several independent seeds
    result["balanced"] = {}
    for seed in SEEDS:
        tot = dict(n=0, ctrl=0, bal=0)
        per = {}
        agg_all = defaultdict(lambda: [0, 0])
        for key, (occ, pool, recs) in cells.items():
            n = ctrl = bal = 0
            agg = defaultdict(lambda: [0, 0])
            bal_strata = 0.0
            for i, x in enumerate(recs):
                r = x["row"]
                rng = random.Random(f"{seed}-{key}-{i}")
                taken = r["stem"] + r["correct"]
                need = Counter(stratum(p) for p, _, _ in r["correct"])
                bg = balanced_groups(rng, occ, pool, r["ch"], need, taken)
                cg = control_groups(rng, occ, pool, r["ch"], len(r["correct"]), taken)
                if bg is None or cg is None:
                    continue
                n += 1
                res = []
                for gs in (cg, bg):
                    order = rng.sample(range(5), 5)
                    allg = [r["correct"]] + gs
                    q = question(r["stem"], [allg[k] for k in order])
                    res.append(R.combined(q) == order.index(0))
                    if gs is bg:
                        best = strata_only(r["stem"], [allg[k] for k in order])
                        bal_strata += (order.index(0) in best) / len(best)
                ctrl += res[0]
                bal += res[1]
                agg[x["ch"]][0] += res[1] - res[0]
                agg[x["ch"]][1] += 1
                agg_all[(key, x["ch"])][0] += res[1] - res[0]
                agg_all[(key, x["ch"])][1] += 1
            cell = dict(n=n, ctrl=ctrl, bal=bal, bal_strata_only=round(bal_strata, 1))
            if n:
                lo, hi = boot(dict(agg), seed=f"bb-{seed}-{key}")
                cell["diff_pp"] = round(100 * (bal - ctrl) / n, 1)
                cell["ci"] = [round(100 * lo, 1), round(100 * hi, 1)]
            per[key] = cell
            tot["n"] += n
            tot["ctrl"] += ctrl
            tot["bal"] += bal
            print(seed, key, cell, flush=True)
        lo, hi = boot(dict(agg_all), seed=f"bb-{seed}-all")
        tot["diff_pp"] = round(100 * (tot["bal"] - tot["ctrl"]) / tot["n"], 2)
        tot["ci"] = [round(100 * lo, 1), round(100 * hi, 1)]
        print(seed, "TOTAL", tot, flush=True)
        result["balanced"][seed] = dict(cells=per, total=tot)
    Path(OUT).write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
