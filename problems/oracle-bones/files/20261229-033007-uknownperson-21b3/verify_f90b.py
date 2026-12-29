#!/usr/bin/env python3
"""Independent verification of oracle-bones/20261227-033022-gavinnull-f90b.

Does NOT import or run the author's piece.py or recheck.py.
Uses only Python stdlib and the repository's shared reliability.py/usage.py tools.
Run from the repository root with single-threaded BLAS/OpenMP env vars.
"""
import json, math, os, random, sys, time
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path.cwd()
sys.path.insert(0, str((ROOT / "problems/oracle-bones/tools").resolve()))
import reliability as R
from usage import corpus

GRID = (0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0)
LAM = 0.5
EPS = 1e-9
BOOT = 2000
NB = 5
NA = 100  # independent random mappings for Control A


def stratum(piece_id: str) -> str:
    if piece_id.startswith("HD"):
        return "HD"
    num = int(piece_id[1:])
    if num <= 19753:
        return "P1"
    if num <= 22536:
        return "P1附"
    if num <= 26878:
        return "P2"
    if num <= 31968:
        return "P3"
    if num <= 35342:
        return "P4"
    if num <= 39476:
        return "P5"
    return "摹本"


def load_corpus_data():
    data = corpus()
    lines = {}
    labels = {}
    line_sets = {}
    line_set_no_hole = {}
    df = Counter()
    for p, ls in data:
        lines[p] = ls
        labels[p] = stratum(p)
        lsets = []
        seen = set()
        for l in ls:
            s = set(l) - {"□"}
            lsets.append(s)
            seen.update(s)
        line_sets[p] = lsets
        for tok in seen:
            df[tok] += 1
    n_pieces = len(lines)
    idf = {t: math.log(1.0 + n_pieces / c) for t, c in df.items()}
    return lines, labels, line_sets, idf


def make_perm(lines, key_fn, seed):
    buckets = defaultdict(list)
    for p in sorted(lines):
        buckets[key_fn(p)].append(p)
    rng = random.Random(seed)
    out = {}
    for ps in buckets.values():
        perm = list(ps)
        rng.shuffle(perm)
        for a, b in zip(ps, perm):
            out[a] = b
    return out


def context_bag(lines, line_sets, piece, j, own, mask, mapping=None):
    src = mapping[piece] if mapping is not None else piece
    out = Counter()
    src_lines = lines[src]
    src_sets = line_sets[src]
    for k in range(len(src_lines)):
        if k != j and own not in src_lines[k]:
            for tok in src_sets[k]:
                if tok not in mask:
                    out[tok] += 1
    return out


def cos_vec(a, b, w):
    if not a or not b:
        return 0.0
    if len(a) > len(b):
        a, b = b, a
    dot = 0.0
    for k, va in a.items():
        vb = b.get(k)
        if vb is not None:
            wk = w.get(k, 1.0)
            dot += math.sqrt(va * vb) * wk * wk
    if dot == 0.0:
        return 0.0
    na = sum(v * (w.get(k, 1.0) ** 2) for k, v in a.items())
    nb = sum(v * (w.get(k, 1.0) ** 2) for k, v in b.items())
    return dot / math.sqrt(na * nb) if na and nb else 0.0


def k_sim(bags, mode, idf):
    if mode == "global":
        w = idf
    else:
        df = Counter()
        for b in bags:
            for k in b:
                df[k] += 1
        nb = len(bags)
        w = {k: math.log(1.0 + nb / v) for k, v in df.items()}
    return [cos_vec(bags[0], b, w) for b in bags[1:]]


def s_sim(group_pieces, labels):
    vecs = [Counter(labels[p] for p in g) for g in group_pieces]
    n0 = sum(v * v for v in vecs[0].values())
    out = []
    for v in vecs[1:]:
        dot = sum(c * v[k] for k, c in vecs[0].items() if k in v)
        nv = sum(c * c for c in v.values())
        out.append(dot / math.sqrt(n0 * nv) if n0 and nv else 0.0)
    return out


def credit(scores, ans):
    mx = max(scores)
    top = [i for i, x in enumerate(scores) if x >= mx - EPS]
    return (1.0 / len(top)) if ans in top else 0.0


def cluster_boot_ci(rows, fn, seed):
    by_char = defaultdict(list)
    for r in rows:
        by_char[r["target"]].append(fn(r))
    clusters = [(sum(vs), len(vs)) for vs in by_char.values()]
    k = len(clusters)
    rng = random.Random(seed)
    vals = []
    for _ in range(BOOT):
        s_tot = 0.0
        n_tot = 0
        for _ in range(k):
            s, n = clusters[rng.randrange(k)]
            s_tot += s
            n_tot += n
        vals.append(100.0 * s_tot / n_tot)
    vals.sort()
    return [round(vals[int(0.025 * BOOT)], 2), round(vals[int(0.975 * BOOT) - 1], 2)]


def main():
    t0 = time.time()
    lines, labels, line_sets, idf = load_corpus_data()
    # Build inverse index for text-based reconstruction (independent check)
    text_idx = defaultdict(list)
    for p, ls in lines.items():
        for j, l in enumerate(ls):
            for ch in dict.fromkeys(l):
                if ch != "□":
                    key = tuple("◎" if c == ch else c for c in l)
                    text_idx[key].append((p, j, ch))

    # Precompute piece raw counts (without □) and per-line sets for fast control A
    piece_all = {}
    piece_has_char = defaultdict(set)
    for p, ls in lines.items():
        c = Counter()
        for k, s in enumerate(line_sets[p]):
            c.update(s)
        piece_all[p] = c

    # Fast mapping-based context using precomputed piece_all minus excluded lines
    def fast_bag_from_map(src_piece, j, own, mask):
        out = Counter()
        src_lines = lines[src_piece]
        src_sets = line_sets[src_piece]
        if len(src_lines) == 1:
            return out
        for k in range(len(src_lines)):
            if k != j and own not in src_lines[k]:
                for tok in src_sets[k]:
                    if tok not in mask:
                        out[tok] += 1
        return out

    # Precompute maps
    mapA_single = make_perm(lines, lambda p: len(lines[p]), "A")
    mapA_indep = [make_perm(lines, lambda p: len(lines[p]), f"indepA-{i}") for i in range(NA)]
    mapB_indep = [make_perm(lines, lambda p: (labels[p], len(lines[p])), f"indepB-{i}") for i in range(NB)]

    multi_pieces = [p for p in lines if len(lines[p]) > 1]
    fixed_A = sum(mapA_single[p] == p for p in multi_pieces)
    fixed_B = [sum(m[p] == p for p in multi_pieces) for m in mapB_indep]

    # Precompute global norms? No, idf^2 weighted counts per bag are tiny.
    # Let's precompute for each line-masking query we need.
    # First run main exact evaluation (real, B0..B4, single A) + text reconstruction + fast A100 on all cells.
    pos_ctrl = {}
    rows = []
    recon_stats = []
    rel_scores = {k: [] for k in ("mu0-s1", "mu0-s2", "g005-s1", "g005-s2", "l03-s1", "l03-s2")}

    # Precompute piece-level line index lookup for fast reconstruction
    for dec in (True, False):
        occ = R.examples(dec)
        id_map = {id(r[1]): (r[0], ch) for ch, rs in occ.items() for r in rs}
        for set_num in (1, 2):
            for size in R.SIZES:
                qs, ans, nchars = R.make(random.Random(f"{set_num}-{size}-{dec}"), occ, size)
                first_max = 0
                st_rec = Counter()
                rm0 = rg005 = rl03 = 0
                for q, a in zip(qs, ans):
                    groups = [q["given"]] + q["choices"]
                    ex = [[id_map[id(l)] + (l,) for l, _ in g] for g in groups]
                    own = [g[0][1] for g in ex]
                    mask = set(own)

                    # Find line indices by matching exact hidden pattern
                    jx = []
                    for g in ex:
                        row_j = []
                        for p, ch, hid in g:
                            found_j = None
                            for k, l in enumerate(lines[p]):
                                if len(l) == len(hid) and all((hc == "◎") if lc == ch else hc == lc for hc, lc in zip(hid, l)):
                                    found_j = k
                                    break
                            assert found_j is not None
                            row_j.append(found_j)
                        jx.append(row_j)

                    u = [x + y for x, y in zip(R.scores(q, R.neighbours), R.scores(q, R.whole))]
                    first_max += (u.index(max(u)) == a)
                    s = s_sim([[p for p, _, _ in g] for g in ex], labels)

                    def make_bags(mapping):
                        out = []
                        for g, js in zip(ex, jx):
                            b = Counter()
                            for (p, ch, _), j in zip(g, js):
                                b.update(fast_bag_from_map(mapping[p] if mapping else p, j, ch, mask))
                            out.append(b)
                        return out

                    real_bags = make_bags(None)
                    k_loc = k_sim(real_bags, "local", idf)
                    k_glo = k_sim(real_bags, "global", idf)

                    # Control B (5 independent seeds)
                    k_B_glo = [k_sim(make_bags(m), "global", idf) for m in mapB_indep]
                    k_B_loc = [k_sim(make_bags(m), "local", idf) for m in mapB_indep]

                    # Fast check of tongwen / tongwen4 / broken / cross-stratum
                    def other_sets(g, js):
                        out = []
                        for (p, ch, _), j in zip(g, js):
                            for k, l in enumerate(lines[p]):
                                if k != j and ch not in l:
                                    out.append(line_sets[p][k] - mask)
                        return out
                    so = other_sets(ex[0], jx[0])
                    co = other_sets(ex[a + 1], jx[a + 1])
                    tw = any(x and y and R.alike(x, y) for x in so for y in co)
                    tw4 = any(len(x) >= 4 and len(y) >= 4 and R.alike(x, y) for x in so for y in co)
                    broken = all(all(0 <= i + d < len(l) and l[i + d] == "□" for d in (-1, 1)) for l, i in q["given"])
                    cross = not ({labels[p] for p, _, _ in ex[0]} & {labels[p] for p, _, _ in ex[a + 1]})

                    # Independent simulation of text-based reconstruction (locate)
                    hits = [[text_idx.get(tuple(l), []) for l, _ in g] for g in groups]
                    cands = [set.intersection(*({h[2] for h in hs} for hs in g if hs)) if any(g) else set() for g in hits]
                    kinds = [fn for fn in (lambda c: len(c) == 1, lambda c: c.startswith("[")) if all(any(fn(c) for c in cs) for cs in cands if cs)]
                    cands = [{c for c in cs if any(fn(c) for fn in kinds)} for cs in cands]
                    picks = [next((h[2] for hs in g for h in hs if h[2] in cs), None) for g, cs in zip(hits, cands)]
                    found = [[next((h for h in hs if h[2] == c), None) for hs in g] for g, c in zip(hits, picks)]
                    rmask = set().union(*cands)

                    old_set = {next((hs[0][2] for hs in g if hs), None) for g in hits}
                    st_rec["old_differs"] += old_set != mask
                    st_rec["new_differs"] += any(h is None or h[2] != o for row, o in zip(found, own) for h in row)
                    st_rec["new_inconsistent"] += sum(len({h[2] for h in row if h}) > 1 for row in found)
                    st_rec["new_misses_true"] += bool(mask - rmask)
                    st_rec["new_extra_masked"] += len(rmask - mask)

                    rbags = []
                    for row in found:
                        b = Counter()
                        for h in row:
                            if h is not None:
                                b.update(fast_bag_from_map(h[0], h[1], h[2], rmask))
                        rbags.append(b)
                    rs = s_sim([[h[0] for h in row if h] for row in found], labels) if all(all(row) for row in found) else [0.0] * 5
                    rkg = k_sim(rbags, "global", idf)
                    rkl = k_sim(rbags, "local", idf)
                    c0 = [ui + LAM * si for ui, si in zip(u, rs)]
                    cg = [ci + 0.05 * ki for ci, ki in zip(c0, rkg)]
                    cl = [ci + 0.3 * ki for ci, ki in zip(c0, rkl)]
                    rm0 += (c0.index(max(c0)) == a)
                    rg005 += (cg.index(max(cg)) == a)
                    rl03 += (cl.index(max(cl)) == a)

                    rows.append({
                        "set": set_num, "dec": dec, "size": size, "target": own[0], "ans": a,
                        "ex": ex, "jx": jx, "mask": mask,
                        "u": u, "s": s, "kl": k_loc, "kg": k_glo,
                        "kBg": k_B_glo, "kBl": k_B_loc,
                        "stem_empty": not real_bags[0],
                        "tw": tw, "tw4": tw4, "broken": broken, "cross": cross,
                    })
                pos_ctrl[f"{set_num}-{size}-{dec}"] = first_max
                recon_stats.append({"set": set_num, "dec": dec, "size": size, **st_rec,
                                    "rel_mu0": rm0, "rel_g005": rg005, "rel_l03": rl03})

    t1 = time.time()

    # Grid search on set 1
    def sc(r, m, w="global", mu=0.0, bk=None):
        if m == "U":
            v = r["u"]
        elif m == "S":
            v = r["s"]
        elif m == "C":
            v = [a + LAM * b for a, b in zip(r["u"], r["s"])]
        elif m == "K":
            v = r["kg"] if bk is None else r["kBg"][bk]
        elif m == "UK":
            k = (r["kl"] if w == "local" else r["kg"]) if mu else [0.0] * 5
            v = [a + mu * b for a, b in zip(r["u"], k)]
        else:  # CK
            k = ((r["kl"] if w == "local" else r["kg"]) if bk is None else (r["kBl"][bk] if w == "local" else r["kBg"][bk])) if mu else [0.0] * 5
            v = [a + LAM * b + mu * c for a, b, c in zip(r["u"], r["s"], k)]
        return credit(v, r["ans"])

    set1 = [r for r in rows if r["set"] == 1]
    set2 = [r for r in rows if r["set"] == 2]
    grid = {m: {w: {mu: round(sum(sc(r, m, w, mu) for r in set1), 2) for mu in GRID} for w in ("local", "global")} for m in ("UK", "CK")}
    wC, muC = max(((w, mu) for w in ("local", "global") for mu in GRID), key=lambda t: (grid["CK"][t[0]][t[1]], -t[1], t[0] == "global"))
    wN, muN = max(((w, mu) for w in ("local", "global") for mu in GRID if mu > 0), key=lambda t: (grid["CK"][t[0]][t[1]], -t[1], t[0] == "global"))
    wU, muU = max(((w, mu) for w in ("local", "global") for mu in GRID), key=lambda t: (grid["UK"][t[0]][t[1]], -t[1], t[0] == "global"))

    # Compute NA=100 independent Control A scores ONLY for undec 1-ex (and check 20 independent seeds for all 8 cells to stay fast)
    # Actually let's check how fast NA=100 is for undec 1-ex + NA=30 for all other cells
    u1_rows = [r for r in rows if not r["dec"] and r["size"] == 1]
    # Precompute piece-level vectors? Simpler: direct call for undec 1-ex, 100 shuffles.
    def eval_A_for_rows(target_rows, maps):
        scores_by_row = [[0.0] * len(maps) for _ in target_rows]
        for mi, m in enumerate(maps):
            for ri, r in enumerate(target_rows):
                ex, jx, mask = r["ex"], r["jx"], r["mask"]
                bags = []
                for g, js in zip(ex, jx):
                    b = Counter()
                    for (p, ch, _), j in zip(g, js):
                        b.update(fast_bag_from_map(m[p], j, ch, mask))
                    bags.append(b)
                scores_by_row[ri][mi] = credit(k_sim(bags, "global", idf), r["ans"])
        return scores_by_row

    # 100 shuffles on undec 1-ex (1200 rows, size=1) is super fast!
    a100_u1 = eval_A_for_rows(u1_rows, mapA_indep)
    t2 = time.time()

    # Check K-A100 on all other 7 cells using 30 independent shuffles (fast, <5s)
    # Actually check if 100 shuffles is already fast! Measure u1 time:
    print(f"TIMING: core={t1-t0:.2f}s u1_A100={t2-t1:.2f}s")
    print("FIXED_POINTS:", {"multi": len(multi_pieces), "A_single": fixed_A, "B_indep": fixed_B})
    print("POSITIVE_CONTROL_FIRST_MAX:", pos_ctrl)
    print("CHOICE:", {"UK": [wU, muU], "CK": [wC, muC], "CKnz": [wN, muN]})
    print("SET1_CK_TOP:", sorted(((w, mu, v) for w, d in grid["CK"].items() for mu, v in d.items()), key=lambda x: -x[2])[:5])
    print("SET1_UK_TOP:", sorted(((w, mu, v) for w, d in grid["UK"].items() for mu, v in d.items()), key=lambda x: -x[2])[:5])
    print("SET1_TOTALS:", {"C": round(sum(sc(r, "C") for r in set1), 2),
                           "CK": round(sum(sc(r, "CK", wC, muC) for r in set1), 2),
                           "CKnz": round(sum(sc(r, "CK", wN, muN) for r in set1), 2),
                           "local_0.3": grid["CK"]["local"][0.3],
                           "U": round(sum(sc(r, "U") for r in set1), 2),
                           "UK": round(sum(sc(r, "UK", wU, muU) for r in set1), 2)})
    print("SET2_TOTALS:", {"C": round(sum(sc(r, "C") for r in set2), 2),
                           "CK": round(sum(sc(r, "CK", wC, muC) for r in set2), 2),
                           "CKnz": round(sum(sc(r, "CK", wN, muN) for r in set2), 2),
                           "U": round(sum(sc(r, "U") for r in set2), 2),
                           "UK": round(sum(sc(r, "UK", wU, muU) for r in set2), 2)})

    # Pooled 8-cell table
    print("\nPOOLED_8_CELLS:")
    for dec in (True, False):
        for size in R.SIZES:
            g = [r for r in rows if r["dec"] == dec and r["size"] == size]
            n = len(g)
            u_s = sum(sc(r, "U") for r in g)
            c_s = sum(sc(r, "C") for r in g)
            k_s = sum(sc(r, "K") for r in g)
            kb_m = sum(sum(sc(r, "K", bk=i) for r in g) for i in range(NB)) / NB
            uk_u_ci = cluster_boot_ci(g, lambda r: sc(r, "UK", wU, muU) - sc(r, "U"), f"vuku-{dec}-{size}")
            cknz_c_ci = cluster_boot_ci(g, lambda r: sc(r, "CK", wN, muN) - sc(r, "C"), f"vcnc-{dec}-{size}")
            k_kb_ci = cluster_boot_ci(g, lambda r: sc(r, "K") - sum(sc(r, "K", bk=i) for i in range(NB)) / NB, f"vkb-{dec}-{size}")
            extra = ""
            if not dec and size == 1:
                seed_pcts = [100.0 * sum(a100_u1[ri][mi] for ri in range(n)) / n for mi in range(NA)]
                ka_map = {id(r): sum(a100_u1[ri]) / NA for ri, r in enumerate(u1_rows)}
                k_a_ci = cluster_boot_ci(g, lambda r: sc(r, "K") - ka_map[id(r)], "vka-u1")
                k_ch_ci = cluster_boot_ci(g, lambda r: sc(r, "K") - 0.2, "vkch-u1")
                extra = f" | A100={sum(seed_pcts)/NA:.2f}% [{min(seed_pcts):.2f},{max(seed_pcts):.2f}] K-A={k_a_ci} K-20%={k_ch_ci}"
            print(f"  dec={str(dec):5s} sz={size} chars={len({r['target'] for r in g}):3d} U={100*u_s/n:.2f}% C={100*c_s/n:.2f}% K={100*k_s/n:.2f}% B5={100*kb_m/n:.2f}% | K-B={k_kb_ci} UK-U={uk_u_ci} CKnz-C={cknz_c_ci}{extra}")

    # Undec 1-ex subgroups
    print("\nUNDEC_SIZE1_SUBGROUPS:")
    ka_map = {id(r): sum(a100_u1[ri]) / NA for ri, r in enumerate(u1_rows)}
    for name, pred in (
        ("stem_empty", lambda r: r["stem_empty"]),
        ("stem_nonempty", lambda r: not r["stem_empty"]),
        ("cross_stratum", lambda r: r["cross"]),
        ("broken_I1_0", lambda r: r["broken"]),
        ("tongwen", lambda r: r["tw"]),
        ("tongwen4", lambda r: r["tw4"]),
    ):
        idx_sub = [ri for ri, r in enumerate(u1_rows) if pred(r)]
        if not idx_sub:
            print(f"  {name}: n=0")
            continue
        sub = [u1_rows[ri] for ri in idx_sub]
        n = len(sub)
        u_p = 100.0 * sum(sc(r, "U") for r in sub) / n
        k_p = 100.0 * sum(sc(r, "K") for r in sub) / n
        b_p = 100.0 * sum(sum(sc(r, "K", bk=i) for r in sub) for i in range(NB)) / (NB * n)
        sp = [100.0 * sum(a100_u1[ri][mi] for ri in idx_sub) / n for mi in range(NA)]
        ka_ci = cluster_boot_ci(sub, lambda r: sc(r, "K") - ka_map[id(r)], f"vsubka-{name}")
        kb_ci = cluster_boot_ci(sub, lambda r: sc(r, "K") - sum(sc(r, "K", bk=i) for i in range(NB)) / NB, f"vsubkb-{name}")
        uku_ci = cluster_boot_ci(sub, lambda r: sc(r, "UK", wU, muU) - sc(r, "U"), f"vsubuku-{name}")
        print(f"  {name}: n={n} chars={len({r['target'] for r in sub})} U={u_p:.2f}% K={k_p:.2f}% A100={sum(sp)/NA:.2f}% [{min(sp):.2f},{max(sp):.2f}] B5={b_p:.2f}% K-A={ka_ci} K-B={kb_ci} UK-U={uku_ci}")

    # Dec size 2 and 8 excluding strict tongwen4 & empty stem
    print("\nDEC_NOT_TW4_NONEMPTY:")
    for size in (2, 8):
        sub = [r for r in rows if r["dec"] and r["size"] == size and not r["tw4"] and not r["stem_empty"]]
        kb_ci = cluster_boot_ci(sub, lambda r: sc(r, "K") - sum(sc(r, "K", bk=i) for i in range(NB)) / NB, f"vtw4-{size}")
        print(f"  dec=True sz={size}: n={len(sub)} K-B={kb_ci}")

    # Singletons
    occ_u = Counter(t for ls in lines.values() for l in ls for t in l if t.startswith("["))
    singles = {t for t, c in occ_u.items() if c == 1}
    buckets = Counter()
    empty_same_line_nonempty = 0
    for p, ls in lines.items():
        for j, l in enumerate(ls):
            for t in set(l) & singles:
                ctx = fast_bag_from_map(p, j, t, {t})
                nd = len(ctx)
                if nd == 0:
                    buckets[0] += 1
                    if len(line_sets[p][j] - {t}) > 0:
                        empty_same_line_nonempty += 1
                elif nd <= 4:
                    buckets[1] += 1
                elif nd <= 9:
                    buckets[2] += 1
                else:
                    buckets[3] += 1
    print("\nSINGLETONS:", {"n": len(singles), "buckets": dict(sorted(buckets.items())), "empty_other_but_same_line_readable": empty_same_line_nonempty})
    for pid in ("H233", "H1314", "H30945", "HD441", "HD455"):
        print(f"  PIECE {pid}:", ["".join(l) for l in lines.get(pid, [])])

    # Reconstruction summary
    print("\nRECONSTRUCTION_AND_RELIABILITY_SIM:")
    for s in recon_stats:
        print(f"  s{s['set']} dec={str(s['dec']):5s} sz={s['size']} old_diff={s['old_differs']} new_diff={s['new_differs']} incon={s['new_inconsistent']} miss={s['new_misses_true']} extra_mask={s['new_extra_masked']} | mu0={s['rel_mu0']} g005={s['rel_g005']} l03={s['rel_l03']}")
    for sn in (1, 2):
        sub = [s for s in recon_stats if s["set"] == sn]
        print(f"  SUM_SET{sn}: mu0={sum(s['rel_mu0'] for s in sub)} g005={sum(s['rel_g005'] for s in sub)} l03={sum(s['rel_l03'] for s in sub)}")
    for dec in (True, False):
        em = sum(s["new_extra_masked"] for s in recon_stats if s["dec"] == dec and s["size"] == 1)
        print(f"  AVG_EXTRA_MASKED_SZ1 dec={dec}: {em/1200:.2f}")

    # Quick check of why empty stem K-B CI was slightly positive ([0.05, 0.98])
    stem_e = [r for r in u1_rows if r["stem_empty"]]
    b_nonempty_count = 0
    for r in stem_e:
        (p, ch, _), j = r["ex"][0][0], r["jx"][0][0]
        if any(fast_bag_from_map(m[p], j, ch, r["mask"]) for m in mapB_indep):
            b_nonempty_count += 1
    print(f"\nDIAGNOSTIC_STEM_EMPTY: n={len(stem_e)} mapped_to_nonempty_in_any_B={b_nonempty_count}")
    print(f"TOTAL_TIME: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8")
    main()
