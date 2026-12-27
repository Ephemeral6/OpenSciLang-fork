#!/usr/bin/env python3
"""Stricter rules for choosing two-character units in the df00 frame (config E).
Usage: python -I -X utf8 units.py corpus.json out.json [--inject]
Frame functions are re-implemented after frames2.py of record 20261227-023105-ephemeral6-df00
(same account, CC BY 4.0). Standard library only.
"""
import json
import random
import sys
from collections import Counter, defaultdict

FRAMEW = set("令乎比叀叶以率弗其翦于在自")
STOP = FRAMEW | {"貞", "卜", "□"}
AGT1 = set("叶以率")
AGT2 = {"弗其", "弗翦", "其翦"}
PAT2 = {"亡害", "不昷"}
WATCH = ["[2lep3]", "般", "乘", "望", "沚", "臣", "雀", "畢", "戉", "射", "犬"]
X = ["占曰", "用不", "牧用", "帚往", "畢今", "畢先", "雀伐", "視戎", "御羌", "伐𢀛", "一封"]
N = ["師般", "望乘", "沚戓", "沚𪭑", "帚好", "帚妌", "射臿", "犬延", "侯告", "伯戓", "危方",
     "多尹", "多臣", "多馬", "亞[gs24s]"]


def g(line, j):
    return line[j] if 0 <= j < len(line) else ""


def is_name(line, s, e):
    """Config B+D frame for the span line[s..e]."""
    prev, nxt = g(line, s - 1), g(line, e + 1)
    nxt2 = nxt + g(line, e + 2)
    return (prev in ("令", "乎") or (prev == "叀" and nxt == "令") or nxt in AGT1 or nxt2 in AGT2
            or prev == "比" or nxt2 in PAT2)


def bigram_stats(corpus):
    infr, outfr, adj = defaultdict(set), defaultdict(set), defaultdict(set)
    piece_has = defaultdict(set)
    for p, lines in corpus:
        for line in lines:
            for t in line:
                piece_has[t].add(p)
            for i in range(len(line) - 1):
                a, b = line[i], line[i + 1]
                if a in STOP or b in STOP:
                    continue
                adj[(a, b)].add(p)
                (infr if is_name(line, i, i + 1) else outfr)[(a, b)].add(p)
    return infr, outfr, adj, piece_has


def choose(stats, rule, theta=0.2, m=1, K=60):
    infr, outfr, adj, piece_has = stats
    topk = set(sorted(piece_has, key=lambda t: -len(piece_has[t]))[:K])
    out = set()
    for k, v in infr.items():
        if len(v) < 2:
            continue
        a, b = k
        n_ab = len(adj[k])
        coh = max(n_ab / len(piece_has[a]), n_ab / len(piece_has[b]))
        ok1 = n_ab >= 3 and coh >= theta
        ok2 = len(outfr[k]) >= m
        ok3 = a not in topk and b not in topk
        if rule == "R0" or (rule == "R1" and ok1) or (rule == "R2" and ok2) or (rule == "R3" and ok3) \
                or (rule == "R4" and ok1 and ok2):
            out.add(k)
    return out


def occ_name(line, i, units):
    if is_name(line, i, i):
        return True
    if i + 1 < len(line) and (line[i], line[i + 1]) in units and is_name(line, i, i + 1):
        return True
    if i >= 1 and (line[i - 1], line[i]) in units and is_name(line, i - 1, i):
        return True
    return False


def occurrences(corpus):
    occ = defaultdict(list)
    for p, lines in corpus:
        for line in lines:
            for i, ch in enumerate(line):
                if ch != "□":
                    occ[ch].append((p, line, i))
    return occ


def table(occ, units, minp=20):
    tab = {}
    for c, rows in occ.items():
        ps = {p for p, _, _ in rows}
        if len(ps) < minp:
            continue
        tab[c] = (len({p for p, l, i in rows if occ_name(l, i, units)}), len(ps))
    return tab


def rank(tab, c):
    me = tab[c][0] / tab[c][1]
    return 1 + sum(k / n > me + 1e-12 for k, n in tab.values())


def pseudo(corpus, units, seed, reps=1000, n=66):
    rng = random.Random(seed)
    by_p = defaultdict(list)
    for p, lines in corpus:
        for line in lines:
            for i, ch in enumerate(line):
                if ch != "□":
                    by_p[p].append((line, i))
    ps_all = sorted(by_p)
    sims = []
    for _ in range(reps):
        k = 0
        for p in rng.sample(ps_all, n):
            line, i = rng.choice(by_p[p])
            k += occ_name(line, i, units)
        sims.append(k / n)
    sims.sort()
    return round(sum(sims) / reps, 4), sims[int(0.975 * reps) - 1]


def inject(corpus):
    fake = []
    for k in range(3):
        fake.append([f"FAKE-P{k}", [["貞", "令", "[zzzz1]", "[zzzz2]", "伐", "某"]]])
        fake.append([f"FAKE-Q{k}", [["某", "[zzzz1]", "[zzzz2]", "來", "某"]]])
    for k in range(30):
        fake.append([f"FAKE-R{k}", [["某", "[zzzz3]", f"[zq{k:03d}]", "某"], ["某", "[zzzz4]", "某"]]])
    fake.append(["FAKE-S0", [["貞", "令", "[zzzz3]", "[zzzz4]", "某"]]])
    fake.append(["FAKE-S1", [["貞", "乎", "[zzzz3]", "[zzzz4]", "某"]]])
    return corpus + fake


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    corpus = json.load(open(sys.argv[1], encoding="utf-8"))
    if "--inject" in sys.argv:
        corpus = inject(corpus)
        st = bigram_stats(corpus)
        pos, neg = ("[zzzz1]", "[zzzz2]"), ("[zzzz3]", "[zzzz4]")
        for name, kw in RULES:
            u = choose(st, name, **kw)
            print(f"{label(name, kw)}: positive selected={pos in u}, negative selected={neg in u}")
        return
    st = bigram_stats(corpus)
    occ = occurrences(corpus)
    out = {}
    for name, kw in RULES:
        lab = label(name, kw)
        u = choose(st, name, **kw)
        names = {"".join(k) for k in u}
        tab = table(occ, u)
        n = len(tab)
        res = dict(n_units=len(u), units=sorted(names),
                   X_kept=[x for x in X if x in names], N_kept=[x for x in N if x in names],
                   n_chars=n, top20=int(n * 0.2),
                   watch={c: (tab[c][0], tab[c][1], rank(tab, c)) for c in WATCH if c in tab},
                   pseudo=pseudo(corpus, u, "L44-" + lab))
        out[lab] = res
        w = res["watch"]
        print(f"[{lab}] units {len(u)}; X kept {len(res['X_kept'])}/11 {res['X_kept']}; N kept {len(res['N_kept'])}/15; "
              f"chars {n} (top20% = {res['top20']}); pseudo mean/q975 {res['pseudo']}")
        print("   " + ", ".join(f"{c} {k}/{m} #{r}" for c, (k, m, r) in w.items()))
        print("   N dropped:", [x for x in N if x not in names])
    json.dump(out, open(sys.argv[2], "w", encoding="utf-8"), ensure_ascii=False, indent=1)


RULES = [("NONE", {}), ("R0", {}), ("R1", {"theta": 0.1}), ("R1", {"theta": 0.2}), ("R1", {"theta": 0.3}),
         ("R2", {"m": 1}), ("R2", {"m": 2}), ("R3", {"K": 30}), ("R3", {"K": 60}), ("R4", {"theta": 0.2, "m": 1})]


def label(name, kw):
    return name + "".join(f"_{k}{v}" for k, v in kw.items())


if __name__ == "__main__":
    main()
