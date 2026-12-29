"""Independent verification of oracle-bones record 20261226-162803-ephemeral6-c665.

Reads problems/oracle-bones/data/corpus.json directly using Python standard
library only; does NOT import or execute any author attachment code.
"""
import json
import math
import random
from collections import Counter, defaultdict

CORPUS_PATH = "problems/oracle-bones/data/corpus.json"
OUT_PATH = "problems/oracle-bones/files/20261229-073103-uknownperson-d901/verify_c665_out.txt"


def is_hd(pid):
    return pid.startswith("HD")


def h_num(pid):
    if pid.startswith("H") and not pid.startswith("HD"):
        digits = []
        for ch in pid[1:]:
            if ch.isdigit():
                digits.append(ch)
            else:
                break
        if digits:
            return int("".join(digits))
    return None


def fisher_two_sided(a, b, c, d):
    """Exact two-sided Fisher test for 2x2 table [[a, b], [c, d]]."""
    n = a + b + c + d
    r1 = a + b
    c1 = a + c

    def hyper(k):
        return (math.comb(c1, k) * math.comb(n - c1, r1 - k)) / math.comb(n, r1)

    p0 = hyper(a)
    lo = max(0, r1 - (n - c1))
    hi = min(r1, c1)
    return sum(p for k in range(lo, hi + 1) if (p := hyper(k)) <= p0 * (1.0 + 1e-12))


def main():
    with open(CORPUS_PATH, "r", encoding="utf-8") as fh:
        corpus = json.load(fh)

    lines_out = []
    def emit(s=""):
        lines_out.append(s)

    # Index pieces and tokens
    total_tokens = 0
    hd_tokens = 0
    tok_occs = defaultdict(list)  # tok -> list of (pid, line_idx, pos, line)
    by_pid = {}
    h_pieces_all = []
    for pid, lines in corpus:
        by_pid[pid] = lines
        hd = is_hd(pid)
        hn = h_num(pid)
        if hn is not None:
            h_pieces_all.append((hn, pid, lines))
        for li, line in enumerate(lines):
            total_tokens += len(line)
            if hd:
                hd_tokens += len(line)
            for pos, tok in enumerate(line):
                tok_occs[tok].append((pid, li, pos, line))

    emit(f"Corpus: {len(corpus)} pieces, {total_tokens} tokens, HD share={hd_tokens/total_tokens:.4f} (all tokens)")
    tot_nb = sum(len([t for t in ln if t != "□"]) for _, lns in corpus for ln in lns)
    hd_nb = sum(len([t for t in ln if t != "□"]) for pid, lns in corpus if is_hd(pid) for ln in lns)
    emit(f"Corpus (excluding '□'): {tot_nb} tokens, HD share={hd_nb/tot_nb:.4f} (author: 0.091)")

    # Part 1: [yo5h3] vs [tq26t]
    emit("\n=== Part 1: [yo5h3] vs [tq26t] ===")
    stats = {}
    for tok in ("[yo5h3]", "[tq26t]"):
        occs = tok_occs[tok]
        pieces = sorted({o[0] for o in occs}, key=lambda p: (is_hd(p), h_num(p) if h_num(p) is not None else int(p[2:])))
        h_ps = [h_num(p) for p in pieces if h_num(p) is not None]
        hd_tok = sum(1 for o in occs if is_hd(o[0]))
        hd_pc = sum(1 for p in pieces if is_hd(p))
        prev_c, next_c, co_c = Counter(), Counter(), Counter()
        prev_split = {"H": Counter(), "HD": Counter()}
        lf = 0
        lf_zai = 0
        for pid, li, pos, line in occs:
            pv = line[pos - 1] if pos > 0 else "^"
            nx = line[pos + 1] if pos + 1 < len(line) else "$"
            prev_c[pv] += 1
            next_c[nx] += 1
            prev_split["HD" if is_hd(pid) else "H"][pv] += 1
            if nx == "$":
                lf += 1
                if pv == "在":
                    lf_zai += 1
            for q, other in enumerate(line):
                if q != pos:
                    co_c[other] += 1
        stats[tok] = (len(occs), hd_tok, len(pieces), hd_pc, set(pieces))
        emit(f"{tok}: n={len(occs)}, pieces={len(pieces)}, HD_tok={hd_tok}/{len(occs)}, HD_pc={hd_pc}/{len(pieces)}")
        emit(f"  H pieces ({len(h_ps)}): {h_ps}")
        emit(f"  HD pieces ({hd_pc}): {[p for p in pieces if is_hd(p)]}")
        emit(f"  prev H={dict(prev_split['H'])}, HD={dict(prev_split['HD'])}")
        emit(f"  line-final={lf}, 在X line-final={lf_zai}")
        emit(f"  top co-occur={co_c.most_common(8)}")

    y_n, y_hdt, y_p, y_hdp, y_ps = stats["[yo5h3]"]
    t_n, t_hdt, t_p, t_hdp, t_ps = stats["[tq26t]"]
    emit(f"shared pieces: {sorted(y_ps & t_ps)}")
    p_tok = fisher_two_sided(y_hdt, y_n - y_hdt, t_hdt, t_n - t_hdt)
    p_pc = fisher_two_sided(y_hdp, y_p - y_hdp, t_hdp, t_p - t_hdp)
    emit(f"Fisher exact (two-sided): tokens p={p_tok:.3e}, pieces p={p_pc:.5f}")

    # Line-final 在X rankings
    for label, filt in [("HD", True), ("H", False)]:
        c = Counter()
        for pid, lines in corpus:
            if is_hd(pid) != filt:
                continue
            for line in lines:
                if len(line) >= 2 and line[-2] == "在":
                    c[line[-1]] += 1
        emit(f"line-final 在X ({label}): {c.most_common(8)}")

    # Split check for target & control chars
    emit("\n=== Split (prev token by H vs HD) ===")
    for tok in ("兇", "䖵", "季", "休", "[xyp0n]", "[yo5h3]", "[tq26t]", "敦"):
        sp = {"H": Counter(), "HD": Counter()}
        for pid, li, pos, line in tok_occs[tok]:
            pv = line[pos - 1] if pos > 0 else "^"
            sp["HD" if is_hd(pid) else "H"][pv] += 1
        emit(f"  {tok:8s} H={dict(sp['H'].most_common(6))}  HD={dict(sp['HD'].most_common(6))}")

    # Part 2: Heji-number clustering
    emit("\n=== Part 2: Heji-number clustering ===")
    h_tok_pieces = defaultdict(set)
    for tok, occs in tok_occs.items():
        for pid, _, _, _ in occs:
            hn = h_num(pid)
            if hn is not None:
                h_tok_pieces[tok].add(hn)

    def zyw_ratio(tok, preps=("在", "于", "往")):
        hit = 0
        den = 0
        for pid, li, pos, line in tok_occs[tok]:
            if h_num(pid) is None:
                continue
            pv = line[pos - 1] if pos > 0 else "^"
            if pv == "□":
                continue
            den += 1
            if pv in preps:
                hit += 1
        return hit, den

    eligible = [t for t, ps in h_tok_pieces.items() if t != "□" and len(ps) >= 5]
    emit(f"chars (excluding '□') with >=5 H pieces: {len(eligible)}")

    def best_window(nums, W):
        s = sorted(nums)
        best_cnt = 0
        best_start = s[0]
        j = 0
        for i in range(len(s)):
            while j < len(s) and s[j] - s[i] < W:
                j += 1
            if j - i > best_cnt:
                best_cnt = j - i
                best_start = s[i]
        return best_cnt, best_start

    for W in (15, 30, 60):
        clustered = []
        high = []
        for tok in eligible:
            ps = h_tok_pieces[tok]
            cnt, st = best_window(ps, W)
            if cnt >= 5 and cnt * 2 >= len(ps):
                hit, den = zyw_ratio(tok)
                clustered.append((tok, len(ps), cnt, st, hit, den))
                if den > 0 and hit * 2 >= den:
                    high.append((st, tok, len(ps), cnt, hit, den))
        high.sort()
        emit(f"W={W:2d} (inwindow>=5 & >=50%): clustered={len(clustered)}, ratio>=0.5 ({len(high)}): " +
             ", ".join(f"{t}@H{st} {h}/{d}" for st, t, _, _, h, d in high))
        if W == 30:
            cl_set = {x[0] for x in clustered}
            cl_h = sum(x[4] for x in clustered)
            cl_d = sum(x[5] for x in clustered)
            ncl_h = 0
            ncl_d = 0
            for tok in tok_occs:
                if tok != "□" and tok not in cl_set and h_tok_pieces.get(tok):
                    h, d = zyw_ratio(tok)
                    ncl_h += h
                    ncl_d += d
            emit(f"  pooled clustered: {cl_h}/{cl_d}, non-clustered (t!='□'): {ncl_h}/{ncl_d}")
            for ct in ("芻", "兕", "夢", "麋", "武丁", "[gx21n]", "[5i4ba]", "徹"):
                ps = h_tok_pieces[ct]
                cnt, st = best_window(ps, 30)
                h, d = zyw_ratio(ct)
                emit(f"  control {ct:8s}: Hpieces={len(ps):2d}, inwin={cnt:2d}, start=H{st}, prev在/于/往={h}/{d}")

    # Part 3: Band statistics & robustness
    emit("\n=== Part 3: Band statistics & robustness (t!='□', prev!='□') ===")
    def band_ratio(lo, hi, preps=("在", "于", "往"), exclude=()):
        hit = 0
        den = 0
        for hn, pid, lines in h_pieces_all:
            if not (lo <= hn <= hi):
                continue
            for line in lines:
                for pos, tok in enumerate(line):
                    if tok == "□" or tok in exclude:
                        continue
                    pv = line[pos - 1] if pos > 0 else "^"
                    if pv == "□":
                        continue
                    den += 1
                    if pv in preps:
                        hit += 1
        return hit, den

    for lbl, lo, hi, preps, excl in [
        ("H7900-8299 在/于/往", 7900, 8299, ("在", "于", "往"), ()),
        ("H8000-8199 在/于/往", 8000, 8199, ("在", "于", "往"), ()),
        ("H0-39999 在/于/往", 0, 39999, ("在", "于", "往"), ()),
        ("excl H7900-8299 在/于/往", 7900, 8299, ("在", "于", "往"), ("[yo5h3]", "[tq26t]")),
        ("excl H0-39999 在/于/往", 0, 39999, ("在", "于", "往"), ("[yo5h3]", "[tq26t]")),
        ("excl H7900-8299 在/往", 7900, 8299, ("在", "往"), ("[yo5h3]", "[tq26t]")),
        ("excl H0-39999 在/往", 0, 39999, ("在", "往"), ("[yo5h3]", "[tq26t]")),
    ]:
        h, d = band_ratio(lo, hi, preps, excl)
        emit(f"  {lbl:28s}: {h}/{d} = {h/d:.4f}")

    # Non-overlapping 400-wide bands
    bands_zyw = []
    bands_zw = []
    for lo in range(0, 40000, 400):
        hi = lo + 399
        hz, dz = band_ratio(lo, hi, ("在", "于", "往"))
        hw, _ = band_ratio(lo, hi, ("在", "往"))
        if dz >= 300:
            bands_zyw.append((hz / dz, f"H{lo}-{hi} {hz}/{dz}={hz/dz:.3f}"))
            bands_zw.append((hw / dz, f"H{lo}-{hi} {hw}/{dz}={hw/dz:.3f}"))
    bands_zyw.sort(reverse=True)
    bands_zw.sort(reverse=True)
    emit(f"non-overlapping 400-wide bands (den>=300): {len(bands_zyw)}")
    emit(f"  top 5 在/于/往: {[x[1] for x in bands_zyw[:5]]}")
    emit(f"  top 5 在/往:    {[x[1] for x in bands_zw[:5]]}")

    # Independent random 400-wide band null (1000 draws)
    rng = random.Random(20261229)
    h7900_r = band_ratio(7900, 8299, ("在", "于", "往"))
    target_r = h7900_r[0] / h7900_r[1]
    null_rs = []
    for _ in range(1000):
        lo = rng.randint(0, 39600)
        h, d = band_ratio(lo, lo + 399, ("在", "于", "往"))
        if d >= 300:
            null_rs.append(h / d)
    null_rs.sort()
    ge_cnt = sum(1 for r in null_rs if r >= target_r)
    emit(f"independent null (1000 random 400-wide, {len(null_rs)} with den>=300): "
         f"median={null_rs[len(null_rs)//2]:.3f}, >=target {ge_cnt}/{len(null_rs)} ({ge_cnt/len(null_rs):.3%})")

    # Check exact quoted lines
    emit("\n=== Quoted Inscriptions Check ===")
    for pid in ("H8048", "H8058", "H33134", "HD206", "H8121", "HD217", "H8154", "H14655", "H7956", "H16986", "HD173"):
        lines = by_pid.get(pid, [])
        joined = ["「" + "".join(ln) + "」" for ln in lines if any(x in "".join(ln) for x in ("yo5h3", "tq26t", "休", "兇"))]
        emit(f"  {pid}: {' | '.join(joined[:6])}")

    with open(OUT_PATH, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines_out) + "\n")
    print("\n".join(lines_out))


if __name__ == "__main__":
    main()
