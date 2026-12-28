#!/usr/bin/env python3
"""Independent re-check of "usage + catalogue stratum" (records 2999 / 24dc).

Run from the repository root:
  PYTHONHASHSEED=0 python3 verify_combo.py out.json [--rank]

Uses only reliability.py / usage.py functions of the repository; question
generation re-implements reliability.make with identical random calls but keeps
the piece numbers, and is checked question by question against reliability.make.
"""
import json, os, random, statistics, sys
from math import sqrt
from pathlib import Path

if os.environ.get("PYTHONHASHSEED") != "0":
    sys.exit("set PYTHONHASHSEED=0")
sys.path.insert(0, str(Path.cwd() / "problems/oracle-bones/tools"))
import reliability as R

LAMBDAS = [0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.25, 1.5, 2, 3, 5]
TOL = 1e-9
# Heji volume ranges (CiNii BN05177578, as quoted in record 443b); HD separate
BOUNDS = [(19753, "P1"), (22536, "P1fu"), (26878, "P2"), (31968, "P3"), (35342, "P4"), (39476, "P5")]


def stratum(piece):
    if piece.startswith("HD"):
        return "HD"
    n = int(piece[1:])
    for hi, name in BOUNDS:
        if n <= hi:
            return name
    raise ValueError(piece)


def make_rows(rng, occ, size, n=R.QUESTIONS):
    """Same random calls as reliability.make; returns row groups as well."""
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
            out.append(dict(ch=ch, given=own[:size], choices=[groups[k] for k in order], ans=order.index(0)))
    return out, pool


def ctx(rows):
    return [[line, line.index("◎")] for _, line, _ in rows]


def usage_scores(given, cands):
    q = {"given": ctx(given), "choices": [ctx(c) for c in cands]}
    a = R.scores(q, R.neighbours)
    b = R.scores(q, R.whole)
    return [x + y for x, y in zip(a, b)]


def vec(rows, lab):
    v = {}
    for p, _, _ in rows:
        v[lab[p]] = v.get(lab[p], 0) + 1
    return v


def cos(a, b):
    d = sum(x * b.get(k, 0) for k, x in a.items())
    return d / sqrt(sum(x * x for x in a.values()) * sum(x * x for x in b.values()))


def credit(s, ans):
    m = max(s)
    top = [i for i, x in enumerate(s) if x >= m - TOL]
    return 1 / len(top) if ans in top else 0.0


def first_max(s, ans):
    return 1.0 if s.index(max(s)) == ans else 0.0


def cluster_ci(items, f, seed=7, reps=2000):
    """items: list of (char, value-tuple); f(sum over items, count) -> pp. Resample characters."""
    by = {}
    for ch, v in items:
        by.setdefault(ch, []).append(v)
    chars = sorted(by)
    rng = random.Random(seed)
    res = []
    for _ in range(reps):
        tot, n = None, 0
        for ch in (rng.choice(chars) for _ in chars):
            for v in by[ch]:
                tot = list(v) if tot is None else [a + b for a, b in zip(tot, v)]
                n += 1
        res.append(f(tot, n))
    res.sort()
    return round(res[int(0.025 * reps)], 4), round(res[int(0.975 * reps) - 1], 4)


def main(out_path, rank):
    pieces = [p for p, _ in R.corpus()]
    lab = {p: stratum(p) for p in pieces}
    counts = {}
    for p in pieces:
        counts[lab[p]] = counts.get(lab[p], 0) + 1
    perm_labels = [lab[p] for p in pieces]
    random.Random("vaeef6e-perm").shuffle(perm_labels)
    plab = dict(zip(pieces, perm_labels))
    result = {"strata_pieces": counts, "cells": {}}
    Q = {}
    for dec in (True, False):
        occ = R.examples(dec)
        for size in R.SIZES:
            for st in (1, 2):
                key = f"{st}-{size}-{dec}"
                qs, pool = make_rows(random.Random(key), occ, size)
                ref, ans_ref, _ = R.make(random.Random(key), occ, size)
                same = all({"given": ctx(q["given"]), "choices": [ctx(c) for c in q["choices"]]} == r and q["ans"] == a
                           for q, r, a in zip(qs, ref, ans_ref))
                for q in qs:
                    q["U"] = usage_scores(q["given"], q["choices"])
                    gv = vec(q["given"], lab)
                    q["S"] = [cos(gv, vec(c, lab)) for c in q["choices"]]
                    pv = vec(q["given"], plab)
                    q["Sp"] = [cos(pv, vec(c, plab)) for c in q["choices"]]
                    q["shared"] = bool(set(gv) & set(vec(q["choices"][q["ans"]], lab)))
                    q["no_hd"] = all(lab[p] != "HD" for g in [q["given"], *q["choices"]] for p, _, _ in g)
                Q[key] = (qs, pool, occ)
                result["cells"][key] = {"identical_to_reliability_make": same,
                                        "builtin_first_max": sum(first_max(q["U"], q["ans"]) for q in qs)}
                print(key, same, result["cells"][key]["builtin_first_max"], flush=True)

    def tot(keys, lam, sk="S"):
        return sum(credit([u + lam * s for u, s in zip(q["U"], q[sk])], q["ans"]) for k in keys for q in Q[k][0])

    set1 = [k for k in Q if k.startswith("1-")]
    set2 = [k for k in Q if k.startswith("2-")]
    grid = {str(l): [round(tot(set1, l), 2), round(tot(set2, l), 2)] for l in LAMBDAS}
    best = max(grid[str(l)][0] for l in LAMBDAS)
    lam = min(l for l in LAMBDAS if grid[str(l)][0] >= best - TOL)
    result["grid_set1_set2"] = grid
    result["lambda"] = lam
    for k in Q:
        result["cells"][k].update(U=round(tot([k], 0), 2), C=round(tot([k], lam), 2),
                                  S=round(sum(credit(q["S"], q["ans"]) for q in Q[k][0]), 2))
    result["set2"] = {"U": round(tot(set2, 0), 2), "S": round(sum(credit(q["S"], q["ans"]) for k in set2 for q in Q[k][0]), 2),
                      "C": round(tot(set2, lam), 2)}

    def per_q(q, sk="S"):
        u = credit(q["U"], q["ans"])
        s = credit(q[sk], q["ans"])
        c = credit([a + lam * b for a, b in zip(q["U"], q[sk])], q["ans"])
        return u, s, c

    pooled = {}
    for dec in (True, False):
        for size in R.SIZES:
            qs = Q[f"1-{size}-{dec}"][0] + Q[f"2-{size}-{dec}"][0]
            name = f"{'dec' if dec else 'undec'}-{size}"
            cell = {}
            for sub, sel in (("all", lambda q: True), ("shared", lambda q: q["shared"]),
                             ("cross", lambda q: not q["shared"]), ("no_hd", lambda q: q["no_hd"])):
                items = [(q["ch"], per_q(q)) for q in qs if sel(q)]
                if not items:
                    cell[sub] = {"n": 0}
                    continue
                u, s, c = (sum(v[i] for _, v in items) for i in range(3))
                cell[sub] = {"n": len(items), "chars": len({ch for ch, _ in items}),
                             "U": round(u, 2), "S": round(s, 2), "C": round(c, 2),
                             "C-U_ci": cluster_ci(items, lambda t, n: 100 * (t[2] - t[0]) / n),
                             "C-S_ci": cluster_ci(items, lambda t, n: 100 * (t[2] - t[1]) / n)}
            items = [(q["ch"], per_q(q, "Sp")) for q in qs]
            u, s, c = (sum(v[i] for _, v in items) for i in range(3))
            cell["permuted"] = {"U": round(u, 2), "S": round(s, 2), "S_pct": round(100 * s / len(items), 1), "C": round(c, 2),
                                "C-U_ci": cluster_ci(items, lambda t, n: 100 * (t[2] - t[0]) / n)}
            pooled[name] = cell
            print(name, cell["all"], flush=True)
    result["pooled"] = pooled

    # robustness of the negative control: many independent label permutations
    perms = {}
    for i in range(50):
        shuf = [lab[p] for p in pieces]
        random.Random(f"vaeef6e-perm-{i}").shuffle(shuf)
        pl = dict(zip(pieces, shuf))
        for dec in (True, False):
            for size in R.SIZES:
                qs = Q[f"1-{size}-{dec}"][0] + Q[f"2-{size}-{dec}"][0]
                s = c = u = 0.0
                for q in qs:
                    gv = vec(q["given"], pl)
                    sp = [cos(gv, vec(ch, pl)) for ch in q["choices"]]
                    s += credit(sp, q["ans"])
                    c += credit([a + lam * b for a, b in zip(q["U"], sp)], q["ans"])
                    u += credit(q["U"], q["ans"])
                perms.setdefault(f"{'dec' if dec else 'undec'}-{size}", []).append((round(100 * s / len(qs), 2), round(c - u, 2)))
    summary = {}
    for k, v in perms.items():
        sp = sorted(x[0] for x in v)
        d = sorted(x[1] for x in v)
        summary[k] = {"S_pct_min_median_max": [sp[0], statistics.median(sp), sp[-1]],
                      "C-U_min_median_max": [d[0], statistics.median(d), d[-1]],
                      "perms_with_C_lt_U": sum(x < -TOL for x in d), "real_C-U": round(pooled[k]["all"]["C"] - pooled[k]["all"]["U"], 2)}
        print("perm50", k, summary[k], flush=True)
    result["perm50"] = summary

    if rank:
        # full-pool ranking: correct group vs one group from every other char of the pool
        out = {}
        for dec in (True, False):
            for size in (1, 2):
                acc = {"U": [], "S": [], "C": []}
                chars = []
                for st in (1, 2):
                    qs, pool, occ = Q[f"{st}-{size}-{dec}"]
                    rng = random.Random(f"vaeef6e-rank-{st}-{size}-{dec}")
                    for q in qs:
                        correct = q["choices"][q["ans"]]
                        taken = list(q["given"]) + list(correct)
                        cands = [correct]
                        for other in pool:
                            if other == q["ch"]:
                                continue
                            got = R.pick(rng, occ[other], size, taken)
                            if got:
                                cands.append(got)
                        U = usage_scores(q["given"], cands)
                        gv = vec(q["given"], lab)
                        S = [cos(gv, vec(c, lab)) for c in cands]
                        C = [a + lam * b for a, b in zip(U, S)]
                        for name, s in (("U", U), ("S", S), ("C", C)):
                            g = sum(x > s[0] + TOL for x in s)
                            e = sum(abs(x - s[0]) <= TOL for x in s)  # includes the correct one
                            acc[name].append((1 / e if g == 0 else 0.0,
                                              sum(1 / (g + k) for k in range(1, e + 1)) / e,
                                              g + (e + 1) / 2, len(cands)))
                        chars.append(q["ch"])
                cell = {"n": len(chars), "candidates_median": statistics.median(a[3] for a in acc["U"])}
                for name in ("U", "S", "C"):
                    a = acc[name]
                    cell[name] = {"top1": round(sum(x[0] for x in a), 2), "top1_pct": round(100 * sum(x[0] for x in a) / len(a), 2),
                                  "MRR": round(sum(x[1] for x in a) / len(a), 4), "median_rank": statistics.median(x[2] for x in a)}
                items = [(ch, (au[0], ac[0], au[1], ac[1])) for ch, au, ac in zip(chars, acc["U"], acc["C"])]
                cell["C-U_top1_ci"] = cluster_ci(items, lambda t, n: 100 * (t[1] - t[0]) / n)
                cell["C-U_MRR_ci"] = cluster_ci(items, lambda t, n: (t[3] - t[2]) / n)
                out[f"{'dec' if dec else 'undec'}-{size}"] = cell
                print("rank", dec, size, json.dumps(cell), flush=True)
        result["rank"] = out
    Path(out_path).write_text(json.dumps(result, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1], "--rank" in sys.argv)
