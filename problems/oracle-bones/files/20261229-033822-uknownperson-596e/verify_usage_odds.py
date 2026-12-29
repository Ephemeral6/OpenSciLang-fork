#!/usr/bin/env python3
"""Independent verification of oracle-bones/usage-odds.

Does NOT import or execute any script written by the author (reader.py,
train.py, evaluate.py, summarize.py, influence.py, checks.py, gains.py).
Reads only frozen JSON parameter files (model.json, even.json, odd.json),
frozen.json, results.json, corpus.json, and repository tools (reliability.py, exam.py).
"""
from collections import Counter
from fractions import Fraction
import hashlib, json, math, random, sys, time
from pathlib import Path

import numpy as np

ROOT = Path.cwd()
MOD_DIR = ROOT / "problems/oracle-bones/files/usage-odds"
sys.path.insert(0, str((ROOT / "problems/oracle-bones/tools").resolve()))
import reliability as R
import exam as E

MISSING = {"□", "◎"}
SLICES = {
    "anonymous": [4 * i + 1 for i in range(13)] + [52, 53],
    "tokens": list(range(54)),
    "profiles": list(range(90)),
    "full": list(range(99)),
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def beta_bf_lgamma(n: int, x: int, y: int, p: float, s: float) -> float:
    a, b = s * p, s * (1.0 - p)
    def lbeta(u, v):
        return math.lgamma(u) + math.lgamma(v) - math.lgamma(u + v)
    def lm(k, m):
        return lbeta(a + k, b + m - k) - lbeta(a, b)
    raw = lm(x + y, 2 * n) - lm(x, n) - lm(y, n)
    base = lm(0, 2 * n) - 2.0 * lm(0, n)
    return raw - base


_BF_CACHE = {}


def beta_bf_cached(n: int, x: int, y: int, p: float, s: float) -> float:
    key = (n, x, y, p, s)
    v = _BF_CACHE.get(key)
    if v is None:
        v = beta_bf_lgamma(n, x, y, p, s)
        _BF_CACHE[key] = v
    return v


def load_model(name: str):
    data = json.loads((MOD_DIR / f"{name}.json").read_text(encoding="utf-8"))
    return {
        k: ({w: i for i, w in enumerate(v)} if k == "vocab" else np.asarray(v, dtype=float))
        for k, v in data.items()
    }


def extract_features(q, model):
    vocab = model["vocab"]
    freq = model["freq"]
    groups = [q["given"], *q["choices"]]
    n = len(groups[0])
    vlen = len(vocab) + 1
    bags = [[Counter() for _ in range(6)] for _ in range(15)]
    pos = np.zeros((9, 6, vlen), dtype=float)
    sents = np.zeros((6 * n, vlen), dtype=float)

    for g_idx, grp in enumerate(groups):
        for r_idx, (line, mask_pos) in enumerate(grp):
            vis = set()
            left_seq = line[:mask_pos][::-1]
            right_seq = line[mask_pos + 1:]
            for side, seq in ((0, left_seq), (1, right_seq)):
                obs = [(d, tok) for d, tok in enumerate(seq, 1) if tok not in MISSING]
                words = {tok for _, tok in obs}
                vis.update(words)
                for d, tok in obs:
                    vid = vocab.get(tok, -1)
                    if d <= 3:
                        bags[2 * (d - 1) + side][g_idx][tok] += 1
                    slot = 2 * (d - 1) + side if d <= 2 else 6 + side
                    pos[slot, g_idx, vid] += 1.0
                    pos[4 + side, g_idx, vid] += 1.0
                    pos[8, g_idx, vid] += 1.0
                bags[6 + side][g_idx].update(words)
                bags[8 + side][g_idx].update({tok for d, tok in obs if d > 2})
                if obs:
                    bags[10 + side][g_idx][obs[0][1]] += 1
                bags[13][g_idx][(side, min(3, len(seq)))] += 1
                bags[14][g_idx][(side, min(3, len(obs)))] += 1
            bags[12][g_idx].update(vis)
            for tok in vis:
                sents[g_idx * n + r_idx, vocab.get(tok, -1)] += 1.0

    # 1. Direct (54 features)
    direct_parts = []
    for slot, bgrp in enumerate(bags):
        div = 1.0 if slot == 12 else (2.0 if 6 <= slot < 10 else 5.0)
        given = bgrp[0]
        g_sum = sum(given.values())
        rows = []
        for other in bgrp[1:]:
            keys = given.keys() | other.keys()
            if slot >= 13:
                acc = math.fsum(beta_bf_cached(n, given[k], other[k], 0.25, 3.0) for k in keys)
                rows.append([acc])
            else:
                t0 = t1 = t2 = t3 = 0.0
                for k in keys:
                    x, y = given[k], other[k]
                    p = float(freq[vocab.get(k, -1)]) / div
                    t0 += beta_bf_cached(n, x, y, p, 3.0)
                    t1 += beta_bf_cached(n, x, y, 0.01, 3.0)
                    t2 += beta_bf_cached(n, x, y, p, 15.0)
                    if x and y:
                        t3 -= math.sqrt(x * y) * math.log(p)
                o_sum = sum(other.values())
                denom = math.sqrt(g_sum * o_sum)
                t3 *= n / max(n, denom)
                rows.append([t0, t1, t2, t3])
        direct_parts.append(np.asarray(rows, dtype=float))
    feat_direct = np.concatenate(direct_parts, axis=1)

    # 2. Profiles (36 features)
    m = np.sqrt(np.maximum(1.0, pos.sum(axis=2, keepdims=True)))
    prof_parts = []
    for basis in model["projection"]:
        s = pos @ basis
        u = s / np.sqrt((s * s).sum(axis=2, keepdims=True) + 0.0001)
        v = s / m
        prof_parts.append((u[:, :1] * u[:, 1:]).sum(axis=2) * (n ** 0.6))
        prof_parts.append(-np.linalg.norm(v[:, :1] - v[:, 1:], axis=2) * math.sqrt(n))
    feat_prof = np.concatenate(prof_parts, axis=0).T

    # 3. Mixtures (9 features)
    logits = sents @ model["table"] + model["log_prior"]
    log_prior = model["log_prior"]
    mix_cols = []
    offset = 0
    lg = np.vectorize(math.lgamma, otypes=[float])
    for k in (6, 16, 32):
        end = offset + 3 * k
        z = logits[:, offset:end].reshape(len(sents), 3, k)
        z = z - z.max(axis=2, keepdims=True)
        post = np.exp(z)
        post /= post.sum(axis=2, keepdims=True)
        cnt = post.reshape(6, n, 3, k).sum(axis=1)
        pi = np.exp(log_prior[offset:end]).reshape(1, 3, k)
        for st in (0.3, 3.0, 30.0):
            h = st * pi
            lh = lg(cnt + h)
            ls = lg(cnt[:1] + cnt[1:] + h)
            mix_cols.append((ls - lh[:1] - lh[1:] + lg(h)).sum(axis=2).mean(axis=1))
        offset = end
    feat_mix = np.stack(mix_cols, axis=1)

    return np.concatenate([feat_direct, feat_prof, feat_mix], axis=1)


def score_q(feat, model, variant="full"):
    return np.round(feat[:, SLICES[variant]] @ model[variant], 9)


def mask_question(q, mode):
    def xf(line, i):
        if mode == "reverse":
            return line[::-1], len(line) - 1 - i
        out = list(line)
        for j, tok in enumerate(out):
            if tok in MISSING:
                continue
            d = abs(j - i)
            keep = (
                (mode == "near" and d <= 2)
                or (mode == "far" and d >= 3)
                or (mode == "left" and j < i)
                or (mode == "right" and j > i)
                or (mode == "blank" and False)
            )
            if not keep:
                out[j] = "□"
        return out, i
    return {
        "given": [xf(l, i) for l, i in q["given"]],
        "choices": [[xf(l, i) for l, i in g] for g in q["choices"]] if mode != "reverse"
                   else [[xf(l, i) for l, i in g] for g in q["choices"]],
    }


def balanced_near_far(q):
    groups = [q["given"], *q["choices"]]
    near_bags, far_bags = [], []
    for grp in groups:
        nb, fb = Counter(), Counter()
        for line, i in grp:
            for side, seq in ((0, line[:i][::-1]), (1, line[i + 1:])):
                ns = [w for d, w in enumerate(seq, 1) if d <= 2 and w not in MISSING]
                fs = [w for d, w in enumerate(seq, 1) if d >= 3 and w not in MISSING]
                k = min(len(ns), len(fs))
                for w in ns[:k]:
                    nb[(side, w)] += 1
                for w in fs[:k]:
                    fb[(side, w)] += 1
        near_bags.append(nb)
        far_bags.append(fb)
    if any(not b for b in near_bags) or any(not b for b in far_bags):
        return None
    def sim(bags):
        def norm(b):
            t = sum(b.values())
            return {k: math.sqrt(v / t) for k, v in b.items()}
        nv = [norm(b) for b in bags]
        g = nv[0]
        return [round(sum(g[k] * v[k] for k in g if k in v), 12) for v in nv[1:]]
    return sim(near_bags), sim(far_bags)


def boot_diff(clusters, col_a, col_b, seed, nboot=5000):
    # clusters: list of (n, a, b)
    k = len(clusters)
    rng = random.Random(seed)
    vals = []
    for _ in range(nboot):
        sn = sa = sb = 0
        for _ in range(k):
            n, a, b = clusters[rng.randrange(k)]
            sn += n
            sa += a
            sb += b
        vals.append(100.0 * (sb - sa) / sn)
    vals.sort()
    return round(vals[int(0.025 * nboot)], 2), round(vals[int(0.975 * nboot) - 1], 2)


def boot_pooled(cell_clusters, seed, nboot=5000):
    # cell_clusters: list of (cell_n, list of (n, base, main))
    rng = random.Random(seed)
    total_w = sum(w for w, _ in cell_clusters)
    pre = []
    for w, cls in cell_clusters:
        pre.append((w, cls, len(cls)))
    vals = []
    for _ in range(nboot):
        num = 0.0
        for w, cls, k in pre:
            sn = sa = sb = 0
            for _ in range(k):
                n, a, b = cls[rng.randrange(k)]
                sn += n
                sa += a
                sb += b
            num += w * (sb - sa) / sn
        vals.append(100.0 * num / total_w)
    vals.sort()
    return round(vals[int(0.025 * nboot)], 2), round(vals[int(0.975 * nboot) - 1], 2)


def cell_min_frac(items, h):
    """Exact minimum ratio (sum d_i) / (sum n_i) keeping h items from items=[(n_i, d_i)]."""
    # Exact DP/enumeration by unique n values (at most 2 unique n per cell in reliability.py)
    by_n = {}
    for n, d in items:
        by_n.setdefault(n, []).append(d)
    for k in by_n:
        by_n[k].sort()
    ns = sorted(by_n)
    assert len(ns) <= 2, f"Expected <=2 unique n per cell, got {ns}"
    best = None
    if len(ns) == 1:
        n0 = ns[0]
        ds = by_n[n0]
        if h <= len(ds):
            best = Fraction(sum(ds[:h]), h * n0)
    else:
        n0, n1 = ns
        d0, d1 = by_n[n0], by_n[n1]
        p0, p1 = [0], [0]
        for x in d0:
            p0.append(p0[-1] + x)
        for x in d1:
            p1.append(p1[-1] + x)
        lo = max(0, h - len(d1))
        hi = min(h, len(d0))
        for c0 in range(lo, hi + 1):
            c1 = h - c0
            val = Fraction(p0[c0] + p1[c1], c0 * n0 + c1 * n1)
            if best is None or val < best:
                best = val
    return best


def main():
    t0 = time.time()
    # 1. Verify frozen.json SHA-256 hashes
    frozen_path = MOD_DIR / "frozen.json"
    frozen = json.loads(frozen_path.read_text(encoding="utf-8"))
    results = json.loads((MOD_DIR / "results.json").read_text(encoding="utf-8"))
    frozen_sha = sha256_file(frozen_path)
    print(f"FROZEN_JSON_SHA_MATCH: {frozen_sha == results['frozen']} ({frozen_sha[:16]}...)")
    bad_hashes = []
    crlf_only = []
    for rel, expected in frozen["sha256"].items():
        raw = (ROOT / rel).read_bytes()
        actual = hashlib.sha256(raw).hexdigest()
        if actual != expected:
            lf_actual = hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest()
            if lf_actual == expected:
                crlf_only.append(rel)
            else:
                bad_hashes.append((rel, expected[:12], actual[:12]))
    print(f"SHA256_FILES_CHECKED: {len(frozen['sha256'])}, MISMATCHES: {len(bad_hashes)}, CRLF_ONLY_LF_MATCH: {len(crlf_only)}", bad_hashes, crlf_only)

    # 2. Verify Beta-binomial log BF numerical consistency (using lgamma identity vs rising factorial)
    def rise(c, x, y):
        lo, hi = min(x, y), max(x, y)
        return math.fsum(math.log1p(hi / (c + i)) for i in range(lo))
    rng_check = random.Random(42)
    max_bf_err = 0.0
    for _ in range(100):
        n = rng_check.choice((1, 2, 4, 8))
        x = rng_check.randint(0, n)
        y = rng_check.randint(0, n)
        p = rng_check.uniform(1e-4, 0.5)
        s = rng_check.choice((3.0, 15.0))
        v1 = beta_bf_lgamma(n, x, y, p, s)
        a, b = p * s, (1.0 - p) * s
        v2 = rise(a, x, y) + rise(b, n - x, n - y) - rise(b, n, n)
        max_bf_err = max(max_bf_err, abs(v1 - v2))
    print(f"BETA_BF_MAX_ERR_100: {max_bf_err:.3e}")

    # 3. Recompute stats from results.json + independent cluster bootstrap + exact rational sensitivity
    cells = [f"{p}{s}" for p in ("D", "U") for s in (1, 2, 4, 8)]
    print("\nRESULTS_JSON_RECOMPUTED:")
    for sn in ("1", "2"):
        tot_base = tot_main = tot_gain = tot_loss = 0
        all_cls = []
        d_cls, u_cls = [], []
        for ck in cells:
            st = results["sets"][sn][ck]["strata"]["all"]
            keys = st["keys"]
            idx = {k: i for i, k in enumerate(keys)}
            cls = [(r[idx["n"]], r[idx["base"]], r[idx["main"]]) for r in st["clusters"]]
            n_q = sum(x[0] for x in cls)
            b_q = sum(x[1] for x in cls)
            m_q = sum(x[2] for x in cls)
            g_q = sum(r[idx["gain"]] for r in st["clusters"])
            l_q = sum(r[idx["loss"]] for r in st["clusters"])
            ci = boot_diff(cls, 1, 2, f"vu-{sn}-{ck}")
            print(f"  s{sn} {ck}: chars={len(cls):3d} {b_q}->{m_q} (+{g_q}/-{l_q}) delta={100*(m_q-b_q)/n_q:+.2f} CI={ci}")
            tot_base += b_q; tot_main += m_q; tot_gain += g_q; tot_loss += l_q
            all_cls.append((n_q, cls))
            if ck.startswith("D"):
                d_cls.append((n_q, cls))
            else:
                u_cls.append((n_q, cls))
        ci_all = boot_pooled(all_cls, f"vu-all-{sn}")
        ci_d = boot_pooled(d_cls, f"vu-d-{sn}")
        ci_u = boot_pooled(u_cls, f"vu-u-{sn}")
        flat_diffs = [x[2] - x[1] for _, cl in all_cls for x in cl]
        up = sum(d > 0 for d in flat_diffs)
        dn = sum(d < 0 for d in flat_diffs)
        eq = sum(d == 0 for d in flat_diffs)
        print(f"  s{sn} TOTAL: {tot_base}->{tot_main}/4800 (+{tot_gain}/-{tot_loss}) delta={100*(tot_main-tot_base)/4800:+.2f} CI={ci_all} | D:{ci_d} U:{ci_u} | clusters up={up} dn={dn} eq={eq}")

    # Set 2 ablations & tie-split & NLL & budget from results.json
    print("\nSET2_ABLATIONS_AND_DIAGNOSTICS (from results.json):")
    agg = Counter()
    s2 = results["sets"]["2"]
    for ck in cells:
        st = s2[ck]["strata"]["all"]
        idx = {k: i for i, k in enumerate(st["keys"])}
        for col in ("base", "main", "anonymous", "tokens", "profiles", "mismatch", "near", "far", "left", "right", "blank", "reverse", "regroup"):
            agg[col] += sum(r[idx[col]] for r in st["clusters"])
    print("  ABLATIONS:", dict(agg))
    print("  TIE_SPLIT_SET2:", {"base": round(sum(s2[ck]["sums"]["base_split"] for ck in cells), 2),
                              "main": round(sum(s2[ck]["sums"]["full_split"] for ck in cells), 2),
                              "nll": round(sum(s2[ck]["sums"]["nll"] for ck in cells) / 4800, 4),
                              "high_n": sum(s2[ck]["totals"]["high_n"] for ck in cells),
                              "high_right": sum(s2[ck]["totals"]["high_right"] for ck in cells)})
    for subk in ("pair_old", "pair_new", "six_new", "single_mask", "clean40", "budget", "parity"):
        nt = bt = mt = gt = lt = st_same = 0
        sub_cls = []
        for ck in cells:
            st = s2[ck]["strata"].get(subk)
            if st is None:
                continue
            idx = {k: i for i, k in enumerate(st["keys"])}
            cls_k = [(r[idx["n"]], r[idx["base"]], r[idx["main"]]) for r in st["clusters"]]
            nt += sum(x[0] for x in cls_k)
            bt += sum(x[1] for x in cls_k)
            mt += sum(x[2] for x in cls_k)
            gt += sum(r[idx["gain"]] for r in st["clusters"])
            lt += sum(r[idx["loss"]] for r in st["clusters"])
            if "same" in idx:
                st_same += sum(r[idx["same"]] for r in st["clusters"])
            sub_cls.extend(cls_k)
        # Note: pooled subset CI by target cluster
        extra = f" same={st_same}" if st_same else ""
        print(f"  SUBSET {subk}: n={nt} {bt}->{mt} (+{gt}/-{lt}) delta={100*(mt-bt)/nt:+.2f}{extra}")
    # Also check D1 anonymous score, pair_new D1/U1, and old exam stored in results.json
    print("  D1_ANONYMOUS:", sum(r[s2["D1"]["strata"]["all"]["keys"].index("anonymous")] for r in s2["D1"]["strata"]["all"]["clusters"]))
    for ck in ("D1", "U1"):
        st = s2[ck]["strata"]["pair_new"]
        idx = {k: i for i, k in enumerate(st["keys"])}
        print(f"  PAIR_NEW_{ck}: n={sum(r[idx['n']] for r in st['clusters'])} {sum(r[idx['base']] for r in st['clusters'])}->{sum(r[idx['main']] for r in st['clusters'])}")
    print("  BUDGET_D_U_SUMS:", {
        "n_D": sum(sum(r[s2[ck]["strata"]["budget"]["keys"].index("n")] for r in s2[ck]["strata"]["budget"]["clusters"]) for ck in ("D1","D2","D4","D8")),
        "far_D": sum(sum(r[s2[ck]["strata"]["budget"]["keys"].index("base")] for r in s2[ck]["strata"]["budget"]["clusters"]) for ck in ("D1","D2","D4","D8")),
        "near_D": sum(sum(r[s2[ck]["strata"]["budget"]["keys"].index("main")] for r in s2[ck]["strata"]["budget"]["clusters"]) for ck in ("D1","D2","D4","D8")),
        "n_U": sum(sum(r[s2[ck]["strata"]["budget"]["keys"].index("n")] for r in s2[ck]["strata"]["budget"]["clusters"]) for ck in ("U1","U2","U4","U8")),
        "far_U": sum(sum(r[s2[ck]["strata"]["budget"]["keys"].index("base")] for r in s2[ck]["strata"]["budget"]["clusters"]) for ck in ("U1","U2","U4","U8")),
        "near_U": sum(sum(r[s2[ck]["strata"]["budget"]["keys"].index("main")] for r in s2[ck]["strata"]["budget"]["clusters"]) for ck in ("U1","U2","U4","U8")),
        "split_far": round(sum(s2[ck]["sums"]["budget_far"] for ck in cells), 2),
        "split_near": round(sum(s2[ck]["sums"]["budget_near"] for ck in cells), 2),
    })

    # Exact rational sensitivity analysis
    print("\nEXACT_RATIONAL_SENSITIVITY:")
    for sn in ("1", "2"):
        cell_items = []
        for ck in cells:
            st = results["sets"][sn][ck]["strata"]["all"]
            idx = {k: i for i, k in enumerate(st["keys"])}
            items = [(r[idx["n"]], r[idx["main"]] - r[idx["base"]]) for r in st["clusters"]]
            cell_items.append((ck, items))
        # Equal target overall
        all_it = [it for _, its in cell_items for it in its]
        eq_all = sum(Fraction(d, n) for n, d in all_it) / len(all_it)
        # Equal cell, equal target within cell
        eq_cell = sum(sum(Fraction(d, n) for n, d in its) / len(its) for _, its in cell_items) / 8
        # DP for worst average across 8 cells after dropping k targets (each cell keeps >=1)
        dp = {0: Fraction(0)}
        dp_table = []
        for ck, its in cell_items:
            m = len(its)
            mins = {drop: cell_min_frac(its, m - drop) for drop in range(m)}
            dp_table.append((ck, m, mins))
            new_dp = {}
            for used, val in dp.items():
                for d, mv in mins.items():
                    tot = used + d
                    if tot <= 50:
                        cand = val + mv
                        if tot not in new_dp or cand < new_dp[tot]:
                            new_dp[tot] = cand
            dp = new_dp
        first_nonpos = next(k for k in sorted(dp) if dp[k] <= 0)
        # Uniform per-cell cap search
        caps = sorted({Fraction(d, m) for _, m, _ in dp_table for d in range(m)})
        first_cap = None
        cap_results = {}
        for cap in (Fraction(1, 20), Fraction(1, 10)):
            val = sum(mins[int(m * cap)] for _, m, mins in dp_table) / 8
            cap_results[str(cap)] = round(float(100 * val), 3)
        for cap in caps:
            val = sum(mins[int(m * cap)] for _, m, mins in dp_table) / 8
            if val <= 0:
                first_cap = (str(cap), round(float(100 * val), 3))
                break
        u8_first = next(d for d in range(dp_table[-1][1]) if dp_table[-1][2][d] <= 0)
        print(f"  s{sn}: eq_all={float(100*eq_all):+.3f} eq_cell={float(100*eq_cell):+.3f} drop10={float(100*dp[10]/8):+.3f} "
              f"first_nonpos_k={first_nonpos} ({float(100*dp[first_nonpos]/8):+.4f} vs k-1:{float(100*dp[first_nonpos-1]/8):+.4f}) "
              f"caps={cap_results} first_cap={first_cap} U8_first_nonpos={u8_first}")

    # 4. Independently run frozen model.json forward inference on Set 1, Set 2, and Old Exam 1-20 & 21-40!
    model = load_model("model")
    t_inf0 = time.time()
    all_s1_lines = set()
    all_s1_given = set()
    all_s1_pairs = set()
    all_s1_qs = set()
    s1_check = {}
    s2_check = {}
    s2_overlap = Counter()
    s2_budget_near = s2_budget_far = s2_budget_n = 0
    s2_rev_ok = s2_blank_ok = s2_u8_blank = 0
    s2_nll = 0.0

    for sn in (1, 2):
        tot_b = tot_m = tot_g = tot_l = 0
        for dec in (True, False):
            occ = R.examples(dec)
            prefix = "D" if dec else "U"
            for size in R.SIZES:
                ck = f"{prefix}{size}"
                qs, ans, _ = R.make(random.Random(f"{sn}-{size}-{dec}"), occ, size)
                b_ok = m_ok = g_ok = l_ok = 0
                for q, a in zip(qs, ans):
                    if sn == 1:
                        g_key = tuple(sorted((tuple(l), pos) for l, pos in q["given"]))
                        c_keys = [tuple(sorted((tuple(l), pos) for l, pos in g)) for g in q["choices"]]
                        all_s1_given.add((ck, g_key))
                        all_s1_pairs.add((ck, tuple(sorted((g_key, c_keys[a])))))
                        all_s1_qs.add((ck, g_key, tuple(sorted(c_keys))))
                        for grp in [q["given"], *q["choices"]]:
                            for l, pos in grp:
                                all_s1_lines.add((tuple(l), pos))
                    else:
                        g_key = tuple(sorted((tuple(l), pos) for l, pos in q["given"]))
                        c_keys = [tuple(sorted((tuple(l), pos) for l, pos in g)) for g in q["choices"]]
                        s2_overlap["q_old"] += (ck, g_key, tuple(sorted(c_keys))) in all_s1_qs
                        s2_overlap["g_old"] += (ck, g_key) in all_s1_given
                        s2_overlap["pair_old"] += (ck, tuple(sorted((g_key, c_keys[a])))) in all_s1_pairs
                        for grp in [q["given"], *q["choices"]]:
                            for l, pos in grp:
                                seen = (tuple(l), pos) in all_s1_lines
                                s2_overlap["lines_total"] += 1
                                s2_overlap["lines_old"] += seen
                                if not dec:
                                    s2_overlap["u_lines_total"] += 1
                                    s2_overlap["u_lines_old"] += seen

                    bu = [x + y for x, y in zip(R.scores(q, R.neighbours), R.scores(q, R.whole))]
                    b_hit = (bu.index(max(bu)) == a)
                    feat = extract_features(q, model)
                    sc_full = score_q(feat, model, "full")
                    m_hit = (int(sc_full.argmax()) == a)
                    b_ok += b_hit; m_ok += m_hit
                    g_ok += (m_hit and not b_hit)
                    l_ok += (b_hit and not m_hit)
                    if sn == 2:
                        z = sc_full - sc_full.max()
                        s2_nll += float(np.log(np.exp(z).sum()) - z[a])
                        nf = balanced_near_far(q)
                        if nf is not None:
                            sn_, sf_ = nf
                            s2_budget_n += 1
                            s2_budget_near += (sn_.index(max(sn_)) == a)
                            s2_budget_far += (sf_.index(max(sf_)) == a)
                        if ck == "U8":
                            fq_bl = extract_features(mask_question(q, "blank"), model)
                            s2_u8_blank += (int(score_q(fq_bl, model, "full").argmax()) == a)
                res_row = (b_ok, m_ok, g_ok, l_ok)
                if sn == 1:
                    s1_check[ck] = res_row
                else:
                    s2_check[ck] = res_row
                tot_b += b_ok; tot_m += m_ok; tot_g += g_ok; tot_l += l_ok
        print(f"\nINDEP_MODEL_INFERENCE_SET{sn}: {tot_b}->{tot_m}/4800 (+{tot_g}/-{tot_l})")
        print("  BY_CELL:", s1_check if sn == 1 else s2_check)

    # Compare our independent inference vs results.json cell-by-cell
    mismatches = []
    for sn, chk in (("1", s1_check), ("2", s2_check)):
        for ck, (b, m, g, l) in chk.items():
            st = results["sets"][sn][ck]["strata"]["all"]
            idx = {k: i for i, k in enumerate(st["keys"])}
            rb = sum(r[idx["base"]] for r in st["clusters"])
            rm = sum(r[idx["main"]] for r in st["clusters"])
            rg = sum(r[idx["gain"]] for r in st["clusters"])
            rl = sum(r[idx["loss"]] for r in st["clusters"])
            if (b, m, g, l) != (rb, rm, rg, rl):
                mismatches.append((sn, ck, (b, m, g, l), (rb, rm, rg, rl)))
    print(f"INDEP_VS_RESULTS_JSON_MISMATCHES: {len(mismatches)}", mismatches)
    print(f"SET2_NLL_INDEP: {s2_nll/4800:.4f}")
    print(f"SET2_OVERLAP_WITH_SET1: {dict(s2_overlap)}")
    print(f"SET2_BUDGET_INDEP: n={s2_budget_n} far={s2_budget_far} near={s2_budget_near} delta={100*(s2_budget_near-s2_budget_far)/s2_budget_n:+.2f}")
    print(f"SET2_U8_BLANK_INDEP: {s2_u8_blank}/600")

    # 5. Old exam 1-20 & 21-40 independent forward inference + overlap check
    old_train_lines = set()
    for lo, hi, label in ((1, 20, "1-20"), (21, 40, "21-40")):
        ob = om = og = ol = 0
        seen_l = tot_l = 0
        for seed in range(lo, hi + 1):
            qs, ans = E.make(random.Random(seed))
            for q, a in zip(qs, ans):
                if lo == 1:
                    for grp in q["choices"]:
                        for l, pos in grp:
                            old_train_lines.add((tuple(l), pos))
                else:
                    for grp in (q["given"], q["choices"][a]):
                        for l, pos in grp:
                            tot_l += 1
                            seen_l += ((tuple(l), pos) in old_train_lines)
                bh = (E.builtin(q) == a)
                mh = (int(score_q(extract_features(q, model), model, "full").argmax()) == a)
                ob += bh; om += mh; og += (mh and not bh); ol += (bh and not mh)
        extra = f" lines_seen_in_1-20_options={seen_l}/{tot_l}" if lo == 21 else ""
        print(f"OLD_EXAM_{label}: {ob}->{om}/1200 (+{og}/-{ol}){extra}")

    print(f"TOTAL_TIME: {time.time()-t0:.2f}s (inference={time.time()-t_inf0:.2f}s)")


if __name__ == "__main__":
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8")
    main()
