"""Independent verification of oracle-bones record 20261227-023105-ephemeral6-df00.

Reads problems/oracle-bones/data/corpus.json directly using Python standard
library only; does NOT import or execute any author attachment code.
"""
import json
import random
from collections import Counter, defaultdict

CORPUS_PATH = "problems/oracle-bones/data/corpus.json"
OUT_PATH = "problems/oracle-bones/files/20261229-073517-uknownperson-55da/verify_df00_out.txt"

STOP_CHARS = set("□令乎比叀叶以率弗其翦于在自貞卜")


def span_hits(line, start, end, use_bi, use_d):
    """Return True if span line[start:end] matches the frame rules."""
    pv = line[start - 1] if start > 0 else ""
    nx = line[end] if end < len(line) else ""
    nx2 = line[end + 1] if end + 1 < len(line) else ""
    if pv in ("令", "乎") or (pv == "叀" and nx == "令"):
        return True
    if use_bi and pv == "比":
        return True
    if nx in ("叶", "以", "率"):
        return True
    if (nx == "弗" and nx2 in ("其", "翦")) or (nx == "其" and nx2 == "翦"):
        return True
    if use_d and ((nx == "亡" and nx2 == "害") or (nx == "不" and nx2 == "昷")):
        return True
    return False


def build_two_char_units(corpus, use_bi, use_d):
    """Find bigrams (a, b) with neither in STOP_CHARS appearing in frame on >=2 pieces."""
    unit_pieces = defaultdict(set)
    for pid, lines in corpus:
        for line in lines:
            L = len(line)
            for i in range(L - 1):
                a, b = line[i], line[i + 1]
                if a in STOP_CHARS or b in STOP_CHARS:
                    continue
                if span_hits(line, i, i + 2, use_bi, use_d):
                    unit_pieces[(a, b)].add(pid)
    return {u for u, ps in unit_pieces.items() if len(ps) >= 2}, unit_pieces


def eval_config(corpus, use_bi, use_units, use_d, units=None):
    if use_units and units is None:
        units, _ = build_two_char_units(corpus, use_bi, use_d)
    tok_pieces = defaultdict(set)
    tok_hits = defaultdict(set)
    by_pid_pos = defaultdict(list)  # for pseudo-char null

    for pid, lines in corpus:
        for line in lines:
            L = len(line)
            for i, tok in enumerate(line):
                if tok == "□":
                    continue
                tok_pieces[tok].add(pid)
                hit = span_hits(line, i, i + 1, use_bi, use_d)
                if not hit and use_units:
                    if i + 1 < L and (tok, line[i + 1]) in units:
                        if span_hits(line, i, i + 2, use_bi, use_d):
                            hit = True
                    if not hit and i > 0 and (line[i - 1], tok) in units:
                        if span_hits(line, i - 1, i + 1, use_bi, use_d):
                            hit = True
                if hit:
                    tok_hits[tok].add(pid)
                by_pid_pos[pid].append(hit)

    elig = {}
    for tok, ps in tok_pieces.items():
        if len(ps) >= 20:
            elig[tok] = (len(tok_hits[tok]), len(ps), len(tok_hits[tok]) / len(ps))
    ratios = [v[2] for v in elig.values()]
    def rank_of(tok):
        r = elig[tok][2]
        return 1 + sum(1 for x in ratios if x > r)

    # Pseudo-character null (1000 draws of 66 pieces)
    rng = random.Random(20261229)
    pids = list(by_pid_pos.keys())
    nulls = []
    for _ in range(1000):
        chosen = rng.sample(pids, 66)
        h = sum(1 for p in chosen if rng.choice(by_pid_pos[p]))
        nulls.append(h / 66.0)
    nulls.sort()
    sr = sorted(ratios)
    return {
        "n_elig": len(elig),
        "mean": sum(ratios) / len(ratios),
        "median": sr[len(sr) // 2],
        "elig": elig,
        "rank": rank_of,
        "null_mean": sum(nulls) / 1000,
        "null_p975": nulls[975],
        "null_max": nulls[-1],
        "units": units,
    }


def main():
    with open(CORPUS_PATH, "r", encoding="utf-8") as fh:
        corpus = json.load(fh)

    out = []
    def emit(s=""):
        out.append(s)

    # Build units for C (use_bi=False, use_d=False) and E (use_bi=True, use_d=True)
    units_C, up_C = build_two_char_units(corpus, False, False)
    units_E, up_E = build_two_char_units(corpus, True, True)
    emit(f"Two-char units: C has {len(units_C)}, E has {len(units_E)}")
    for u in (("沚", "𪭑"), ("沚", "戓"), ("師", "般"), ("望", "乘"), ("多", "臣"), ("占", "曰")):
        emit(f"  unit {''.join(u)}: C_pieces={len(up_C.get(u, ()))}, E_pieces={len(up_E.get(u, ()))}, "
             f"in_C={u in units_C}, in_E={u in units_E}")
    in_u_2lep3 = ["".join(u) for u in units_E if "[2lep3]" in u]
    emit(f"  units containing [2lep3] in E: {in_u_2lep3}")

    configs = [
        ("A (orig)",       False, False, False, None),
        ("B (+比)",        True,  False, False, None),
        ("C (+units)",     False, True,  False, units_C),
        ("D (+亡害/不昷)", False, False, True,  None),
        ("E (all)",        True,  True,  True,  units_E),
    ]
    emit("\n=== Configurations A-E ===")
    res_map = {}
    for label, ub, uu, ud, us in configs:
        res = eval_config(corpus, ub, uu, ud, us)
        res_map[label] = res
        el = res["elig"]
        rk = res["rank"]
        emit(f"{label:14s}: n={res['n_elig']}, 2lep3={el['[2lep3]'][0]}/{el['[2lep3]'][1]} (#{rk('[2lep3]')}, {el['[2lep3]'][2]:.1%}) | "
             f"沚={el['沚'][0]}/{el['沚'][1]} (#{rk('沚')}) | 雀=#{rk('雀')} | 畢=#{rk('畢')} | 戉=#{rk('戉')} | "
             f"mean={res['mean']:.3f}, med={res['median']:.3f}, null97.5={res['null_p975']:.1%}, nullmax={res['null_max']:.1%}")

    # Check gainers for C and D mentioned in prose: 般, 乘, 臣, 卒, 貞
    emit("\nSelected char counts (A -> B / C / D / E):")
    for ch in ("般", "乘", "臣", "卒", "貞"):
        parts = []
        for label in ("A (orig)", "B (+比)", "C (+units)", "D (+亡害/不昷)", "E (all)"):
            el = res_map[label]["elig"]
            parts.append(f"{label[0]}={el[ch][0]}/{el[ch][1]}" if ch in el else f"{label[0]}=N/A")
        emit(f"  {ch}: " + ", ".join(parts))

    # Error injections under E:
    # 1) Mask +-3 around [2lep3] with '□'
    inj_2lep3 = 0
    tot_2lep3 = 0
    for pid, lines in corpus:
        for line in lines:
            for i, tok in enumerate(line):
                if tok != "[2lep3]":
                    continue
                tot_2lep3 += 1
                m = list(line)
                for d in (-3, -2, -1, 1, 2, 3):
                    if 0 <= i + d < len(m):
                        m[i + d] = "□"
                hit = span_hits(m, i, i + 1, True, True)
                if not hit:
                    if i + 1 < len(m) and (tok, m[i + 1]) in units_E:
                        hit = span_hits(m, i, i + 2, True, True)
                    if not hit and i > 0 and (m[i - 1], tok) in units_E:
                        hit = span_hits(m, i - 1, i + 1, True, True)
                if hit:
                    inj_2lep3 += 1

    # 2) Mask 𪭑 and 戓 immediately after 沚 with '□', evaluate E
    zhi_mask_pieces = set()
    for pid, lines in corpus:
        for line in lines:
            m = list(line)
            for i in range(len(m) - 1):
                if m[i] == "沚" and m[i + 1] in ("𪭑", "戓"):
                    m[i + 1] = "□"
            for i, tok in enumerate(m):
                if tok != "沚":
                    continue
                hit = span_hits(m, i, i + 1, True, True)
                if not hit:
                    if i + 1 < len(m) and (tok, m[i + 1]) in units_E:
                        hit = span_hits(m, i, i + 2, True, True)
                    if not hit and i > 0 and (m[i - 1], tok) in units_E:
                        hit = span_hits(m, i - 1, i + 1, True, True)
                if hit:
                    zhi_mask_pieces.add(pid)
    emit(f"\nError injection E (mask +-3 around [2lep3]): {inj_2lep3}/{tot_2lep3} tokens")
    emit(f"Error injection E (mask 𪭑/戓 after 沚): 沚={len(zhi_mask_pieces)}/39 pieces")

    # Quoted inscriptions check
    emit("\nQuoted Inscriptions Check:")
    by_pid = {pid: lines for pid, lines in corpus}
    for pid, key in [
        ("H3948", "沚"), ("H6419", "沚"), ("H33074", "沚"),
        ("H33106", "沚"), ("H619", "沚"), ("H4015", "[2lep3]"),
        ("H17082", "[2lep3]"), ("H32048", "[2lep3]"),
    ]:
        hits = ["「" + "".join(ln) + "」" for ln in by_pid.get(pid, []) if key in ln]
        emit(f"  {pid:6s}: {' | '.join(hits[:4])}")

    with open(OUT_PATH, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
