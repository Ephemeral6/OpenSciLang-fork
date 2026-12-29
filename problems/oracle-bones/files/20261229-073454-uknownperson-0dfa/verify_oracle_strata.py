"""Independent verification for oracle-bones/20261226-133417-gavinnull-443b.

Single-threaded, Python standard library + shared repo tools (reliability.py, usage.py).
Never reads, imports, or executes the author's period.py.
Uses an independent RNG seed for distractor redraw / balancing and bootstrap CIs.
"""
from __future__ import annotations

import json
import math
import random
import re
import sys
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "problems" / "oracle-bones" / "tools"))
import reliability as rel  # noqa: E402
import usage  # noqa: E402


def stratum_of(piece: str) -> str:
    """Catalogue stratum from Heji (CiNii BN05177578) / Huadong (HD) piece ID."""
    if piece.startswith("HD"):
        return "HD"
    m = re.match(r"^H(\d+)", piece)
    if not m:
        raise ValueError(f"Unrecognized piece ID: {piece}")
    n = int(m.group(1))
    if n <= 19753:
        return "P1"
    if n <= 22536:
        return "P1附"
    if n <= 26878:
        return "P2"
    if n <= 29695:
        return "P3"
    if n <= 31968:
        return "P3"
    if n <= 35342:
        return "P4"
    if n <= 39476:
        return "P5"
    raise ValueError(f"Piece number beyond 39476: {piece}")


def era_of(s: str):
    if s == "HD":
        return None
    if s == "P1附":
        return "P1"
    return s


def cos_sim_counter(a: Counter, b: Counter) -> float:
    dot = sum(v * b[k] for k, v in a.items() if k in b)
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return dot / (na * nb) if na and nb else 0.0


def stratum_only_score(given_st: list[str], choices_st: list[list[str]], ans: int) -> float:
    cg = Counter(given_st)
    sims = [cos_sim_counter(cg, Counter(cs)) for cs in choices_st]
    mx = max(sims)
    ties = [i for i, v in enumerate(sims) if abs(v - mx) < 1e-12]
    return 1.0 / len(ties) if ans in ties else 0.0


def fast_examples(deciphered: bool, tok_id: dict):
    """Exact bitmask-accelerated equivalent of reliability.examples(deciphered).

    Stores tuples (piece, hidden_line, word_set, bitmask, word_len) so overlap
    checks match reliability.alike identically while running ~100x faster.
    """
    occ = {}
    for piece, lines in usage.corpus():
        for line in lines:
            for ch in dict.fromkeys(line):
                if ch != "□" and (len(ch) == 1 if deciphered else ch.startswith("[")):
                    hidden = ["◎" if c == ch else c for c in line]
                    wset = rel.words(hidden)
                    mask = 0
                    for w in wset:
                        bid = tok_id.get(w)
                        if bid is None:
                            bid = len(tok_id)
                            tok_id[w] = bid
                        mask |= 1 << bid
                    occ.setdefault(ch, []).append((piece, hidden, wset, mask, len(wset)))
    out = {}
    for ch, rows in occ.items():
        keep = []
        keep_pieces = set()
        for row in rows:
            p, _, _, m, lw = row
            if p in keep_pieces:
                continue
            dup = False
            for _, _, _, om, olw in keep:
                if lw == 0 and olw == 0:
                    dup = True
                    break
                if lw < 0.6 * olw or olw < 0.6 * lw:
                    continue
                inter = (m & om).bit_count()
                if inter >= 0.6 * (lw + olw - inter):
                    dup = True
                    break
            if not dup:
                keep.append(row)
                keep_pieces.add(p)
        out[ch] = keep
    return out


def fast_alike(r1, r2) -> bool:
    lw, olw = r1[4], r2[4]
    if lw == 0 and olw == 0:
        return True
    if lw < 0.6 * olw or olw < 0.6 * lw:
        return False
    inter = (r1[3] & r2[3]).bit_count()
    return inter >= 0.6 * (lw + olw - inter)


def fast_pick(rng: random.Random, rows, n: int, taken):
    got = []
    for row in rng.sample(rows, len(rows)):
        p = row[0]
        if not any(p == old[0] or fast_alike(row, old) for old in taken + got):
            got.append(row)
            if len(got) == n:
                return got
    return []


def build_questions_with_pieces(seed_str: str, occ: dict, size: int, n: int = 600):
    """Exact mirror of reliability.make that also tracks piece IDs and target chars."""
    rng = random.Random(seed_str)
    pool = sorted(c for c, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
    qs = []
    while len(qs) < n:
        for ch in rng.sample(pool, len(pool))[:n - len(qs)]:
            own = rng.sample(occ[ch], 2 * size)
            groups, taken = [own[size:]], list(own)
            for other in rng.sample(pool, len(pool)):
                if len(groups) == 5:
                    break
                got = fast_pick(rng, occ[other], size, taken) if other != ch else []
                if got:
                    groups.append(got)
                    taken += got
            if len(groups) < 5:
                raise RuntimeError("Not enough inscriptions")
            order = rng.sample(range(5), 5)
            ans = order.index(0)
            qs.append({
                "char": ch,
                "given_rows": own[:size],
                "choice_rows": [groups[k] for k in order],
                "ans": ans,
            })
    return qs, pool


def to_rel_q(given_rows, choice_rows):
    show = lambda rows: [[row[1], row[1].index("◎")] for row in rows]
    return {"given": show(given_rows), "choices": [show(g) for g in choice_rows]}


def pick_with_comp(rng: random.Random, by_s: dict, target_comp: Counter, taken):
    """Draw len=sum(target_comp) rows matching exact stratum composition without piece/text overlap."""
    for s, need in target_comp.items():
        if len(by_s.get(s, ())) < need:
            return []
    got = []
    # Match each required stratum
    for s, need in sorted(target_comp.items()):
        cands = by_s[s]
        picked_s = 0
        for row in rng.sample(cands, len(cands)):
            p = row[0]
            if not any(p == old[0] or fast_alike(row, old) for old in taken + got):
                got.append(row)
                picked_s += 1
                if picked_s == need:
                    break
        if picked_s < need:
            return []
    return got


def cluster_bootstrap_ci(records, n_boot: int = 2000, seed: int = 20261229):
    """records: list of (char, val) or (char, num, den). Cluster bootstrap by char."""
    by_c = {}
    for ch, val in records:
        by_c.setdefault(ch, []).append(val)
    keys = sorted(by_c.keys())
    if not keys:
        return None
    rng = random.Random(seed)
    m = len(keys)
    # Precompute (sum_val, count) per cluster
    sums = [sum(by_c[k]) for k in keys]
    cnts = [len(by_c[k]) for k in keys]
    boots = []
    for _ in range(n_boot):
        ts = 0.0
        tc = 0
        for _ in range(m):
            idx = rng.randrange(m)
            ts += sums[idx]
            tc += cnts[idx]
        boots.append(100.0 * ts / tc)
    boots.sort()
    return boots[int(0.025 * n_boot)], boots[int(0.975 * n_boot)]


def main():
    t0 = time.perf_counter()
    print("=== 1. Corpus catalogue-stratum counts ===")
    pieces = usage.corpus()
    st_counts = Counter(stratum_of(p) for p, _ in pieces)
    print(f"Total pieces = {len(pieces)} (expected 10077)")
    for s in ("P1", "P2", "P3", "P4", "P1附", "P5", "HD"):
        print(f"  {s:4s}: {st_counts[s]}")
    assert len(pieces) == 10077
    assert (st_counts["P1"], st_counts["P2"], st_counts["P3"], st_counts["P4"],
            st_counts["P1附"], st_counts["P5"], st_counts["HD"]) == (5998, 1294, 808, 807, 643, 363, 164)

    # Pre-verify output.json path exists and load for comparison
    with open(ROOT / "problems/oracle-bones/files/20261226-133417-gavinnull-443b/output.json", "r", encoding="utf-8") as f:
        ref = json.load(f)
    ref_pooled = {(x["deciphered"], x["size"]): x for x in ref["pooled"]}

    tok_id = {}
    occ_map = {True: fast_examples(True, tok_id), False: fast_examples(False, tok_id)}
    print(f"Built fast_examples in {time.perf_counter() - t0:.2f}s (vocab={len(tok_id)})")
    by_s_map = {}
    for dec in (True, False):
        m = {}
        for ch, rows in occ_map[dec].items():
            d = {}
            for row in rows:
                d.setdefault(stratum_of(row[0]), []).append(row)
            m[ch] = d
        by_s_map[dec] = m

    print("\n=== 2. Original 16 cells (sets 1+2): usage score vs stratum-only score ===")
    all_q_by_cell = {}
    for dec in (True, False):
        for size in (1, 2, 4, 8):
            orig_ok = 0
            st_ok = 0.0
            same_n = same_ok = cross_n = cross_ok = 0
            cross_chars = set()
            cross_recs = []
            cross_pairs = Counter()
            era_n = era_ok = era_d_hd = 0
            era_chars = set()
            era_recs = []
            era_nohd_n = era_nohd_ok = 0
            era_nohd_chars = set()
            era_nohd_recs = []
            items = []
            for snum in (1, 2):
                qs, pool = build_questions_with_pieces(f"{snum}-{size}-{dec}", occ_map[dec], size)
                for q in qs:
                    rq = to_rel_q(q["given_rows"], q["choice_rows"])
                    pred = rel.combined(rq)
                    ok = int(pred == q["ans"])
                    orig_ok += ok
                    gst = [stratum_of(r[0]) for r in q["given_rows"]]
                    cst = [[stratum_of(r[0]) for r in g] for g in q["choice_rows"]]
                    st_ok += stratum_only_score(gst, cst, q["ans"])

                    ans_st = cst[q["ans"]]
                    if set(gst) & set(ans_st):
                        same_n += 1
                        same_ok += ok
                    else:
                        cross_n += 1
                        cross_ok += ok
                        cross_chars.add(q["char"])
                        cross_recs.append((q["char"], ok))
                        k1 = "+".join(sorted(set(gst)))
                        k2 = "+".join(sorted(set(ans_st)))
                        cross_pairs["|".join(sorted((k1, k2)))] += 1

                    # Historical-era sensitivity (merge P1附 -> P1, exclude HD)
                    g_era = [era_of(x) for x in gst]
                    a_era = [era_of(x) for x in ans_st]
                    if None not in g_era and None not in a_era and not (set(g_era) & set(a_era)):
                        era_n += 1
                        era_ok += ok
                        era_chars.add(q["char"])
                        era_recs.append((q["char"], ok))
                        any_hd = any("HD" in cs for i, cs in enumerate(cst) if i != q["ans"])
                        if any_hd:
                            era_d_hd += 1
                        else:
                            era_nohd_n += 1
                            era_nohd_ok += ok
                            era_nohd_chars.add(q["char"])
                            era_nohd_recs.append((q["char"], ok))
                    items.append((q, pool, ok, gst, ans_st))
            all_q_by_cell[(dec, size)] = items
            rp = ref_pooled[(dec, size)]
            print(f"[dec={str(dec):5s} size={size}] orig={orig_ok} (ref {rp['orig']})  st_only={st_ok:.2f} (ref {rp['orig_period']})  "
                  f"same={same_ok}/{same_n}  cross={cross_ok}/{cross_n}")
            assert orig_ok == rp["orig"]
            assert abs(st_ok - rp["orig_period"]) < 0.02
            assert (same_n, same_ok) == tuple(rp["orig_same_stratum"])
            assert (cross_n, cross_ok) == tuple(rp["orig_cross_stratum"])

            if size == 1 and not dec:
                ci_c = cluster_bootstrap_ci(cross_recs, n_boot=2000, seed=101)
                ci_e = cluster_bootstrap_ci(era_recs, n_boot=2000, seed=102)
                ci_en = cluster_bootstrap_ci(era_nohd_recs, n_boot=2000, seed=103)
                print(f"  -> undec size=1 cross: {cross_ok}/{cross_n} ({100*cross_ok/cross_n:.1f}%), chars={len(cross_chars)}, CI=[{ci_c[0]:.2f}%, {ci_c[1]:.2f}%] (ref [9.87, 26.08])")
                print(f"     top pairs: {cross_pairs.most_common(3)}")
                print(f"  -> cross_era: {era_ok}/{era_n} ({100*era_ok/era_n:.1f}%), chars={len(era_chars)}, dist_with_HD={era_d_hd}, CI=[{ci_e[0]:.2f}%, {ci_e[1]:.2f}%] (ref [7.08, 20.95])")
                print(f"  -> cross_era_no_hd: {era_nohd_ok}/{era_nohd_n} ({100*era_nohd_ok/era_nohd_n:.1f}%), chars={len(era_nohd_chars)}, CI=[{ci_en[0]:.2f}%, {ci_en[1]:.2f}%] (ref [3.19, 18.0])")
                assert (era_n, era_ok) == (233, 31) and era_d_hd == 134 and (era_nohd_n, era_nohd_ok) == (99, 10)
            if size == 1 and dec:
                ci_d = cluster_bootstrap_ci(cross_recs, n_boot=2000, seed=104)
                print(f"  -> dec size=1 cross: {cross_ok}/{cross_n} ({100*cross_ok/cross_n:.1f}%), chars={len(cross_chars)}, CI=[{ci_d[0]:.2f}%, {ci_d[1]:.2f}%] (ref [21.7, 34.6])")

    print("\n=== 3. Independent distractor redraw vs stratum-balanced redraw (independent seed) ===")
    ind_rng = random.Random(20261229)
    tot_n = tot_red = tot_bal = 0
    pooled_diffs = []
    for dec in (True, False):
        for size in (1, 2, 4, 8):
            items = all_q_by_cell[(dec, size)]
            n_bal = 0
            red_ok = bal_ok = 0
            bal_st_ok = 0.0
            red_st_ok = 0.0
            cell_diffs = []
            for q, pool, _, gst, ans_st in items:
                target_comp = Counter(ans_st)
                own_taken = list(q["given_rows"]) + list(q["choice_rows"][q["ans"]])
                # Independent balanced draw of 4 distractors
                bal_dist = []
                taken_b = list(own_taken)
                for other in ind_rng.sample(pool, len(pool)):
                    if len(bal_dist) == 4:
                        break
                    if other == q["char"]:
                        continue
                    got = pick_with_comp(ind_rng, by_s_map[dec][other], target_comp, taken_b)
                    if got:
                        bal_dist.append(got)
                        taken_b += got
                if len(bal_dist) < 4:
                    continue
                # Independent unconstrained redraw of 4 distractors
                red_dist = []
                taken_r = list(own_taken)
                for other in ind_rng.sample(pool, len(pool)):
                    if len(red_dist) == 4:
                        break
                    if other == q["char"]:
                        continue
                    got = fast_pick(ind_rng, occ_map[dec][other], size, taken_r)
                    if got:
                        red_dist.append(got)
                        taken_r += got
                if len(red_dist) < 4:
                    continue
                # Place correct group at original answer index
                ans = q["ans"]
                def place(dists):
                    out = []
                    it = iter(dists)
                    for i in range(5):
                        out.append(q["choice_rows"][ans] if i == ans else next(it))
                    return out
                cb = place(bal_dist)
                cr = place(red_dist)
                ok_b = int(rel.combined(to_rel_q(q["given_rows"], cb)) == ans)
                ok_r = int(rel.combined(to_rel_q(q["given_rows"], cr)) == ans)
                bal_ok += ok_b
                red_ok += ok_r
                bal_st_ok += stratum_only_score(gst, [[stratum_of(r[0]) for r in g] for g in cb], ans)
                red_st_ok += stratum_only_score(gst, [[stratum_of(r[0]) for r in g] for g in cr], ans)
                n_bal += 1
                diff = ok_b - ok_r
                cell_diffs.append((q["char"], diff))
                pooled_diffs.append((q["char"], diff))

            if n_bal > 0:
                dp = 100.0 * (bal_ok - red_ok) / n_bal
                ci = cluster_bootstrap_ci(cell_diffs, n_boot=1000, seed=200 + size)
                print(f"[dec={str(dec):5s} size={size}] n={n_bal:4d} (ref {ref_pooled[(dec,size)]['balanced_n']:4d})  "
                      f"redraw={red_ok:4d}  bal={bal_ok:4d}  diff={dp:+.2f}pp CI=[{ci[0]:+.2f},{ci[1]:+.2f}]  "
                      f"bal_st={100*bal_st_ok/n_bal:.2f}%")
                assert abs(bal_st_ok / n_bal - 0.2) < 1e-12
                tot_n += n_bal
                tot_red += red_ok
                tot_bal += bal_ok
            else:
                print(f"[dec={str(dec):5s} size={size}] n=0 (unbalanceable, matches ref)")
                assert ref_pooled[(dec, size)]["balanced_n"] == 0

    tot_dp = 100.0 * (tot_bal - tot_red) / tot_n
    tot_ci = cluster_bootstrap_ci(pooled_diffs, n_boot=2000, seed=303)
    print(f"POOLED (7 cells, indep seed): n={tot_n}  redraw={tot_red} ({100*tot_red/tot_n:.1f}%)  "
          f"bal={tot_bal} ({100*tot_bal/tot_n:.1f}%)  diff={tot_dp:+.2f}pp CI=[{tot_ci[0]:+.2f}, {tot_ci[1]:+.2f}] (ref -2.7pp [-3.68, -1.74])")

    print("\n=== 4. Specific character example: [tq26t] vs [yo5h3] ===")
    occ_all = usage.occurrences(pieces)
    for tag in ("[tq26t]", "[yo5h3]"):
        rows = occ_all[tag]
        after_zai = sum(1 for _, line, i in rows if i > 0 and line[i - 1] == "在")
        st_d = Counter(stratum_of(p) for p, _, _ in rows)
        print(f"  {tag}: total={len(rows)}, after 在={after_zai}, strata={dict(st_d)}")
    shared = {p for p, _, _ in occ_all["[tq26t]"]} & {p for p, _, _ in occ_all["[yo5h3]"]}
    print(f"  shared pieces between [tq26t] and [yo5h3]: {len(shared)}")
    assert len(shared) == 0
    piece_dict = dict(pieces)
    for pid, expected_sub in [
        ("HD217", "丁未歲[a675c]彘一在[tq26t]"),
        ("H33134", "癸卯貞旬亡祸在[yo5h3]"),
        ("H8058", "□入五在[yo5h3]"),
    ]:
        texts = ["".join(l) for l in piece_dict[pid]]
        ok = any(expected_sub in t for t in texts)
        print(f"  quote {pid} '{expected_sub}': {'MATCH' if ok else 'MISS'}")
        assert ok

    print(f"\nALL INDEPENDENT CHECKS PASSED in {time.perf_counter() - t0:.2f}s")


if __name__ == "__main__":
    main()
