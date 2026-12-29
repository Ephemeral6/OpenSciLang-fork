"""Independent verification of oracle-bones record 20261227-015712-ephemeral6-e772.

Reads problems/oracle-bones/data/corpus.json directly using Python standard
library only; does NOT import or execute any author attachment code.
"""
import json
import random
from collections import Counter, defaultdict

CORPUS_PATH = "problems/oracle-bones/data/corpus.json"
OUT_PATH = "problems/oracle-bones/files/20261229-073328-uknownperson-1cde/verify_e772_out.txt"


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


def stratum(pid):
    if pid.startswith("HD"):
        return "HD"
    n = h_num(pid)
    if n is None:
        return "OTHER"
    if n <= 19753:
        return "P1"
    if n <= 22536:
        return "P1a"
    if n <= 26878:
        return "P2"
    if n <= 31968:
        return "P3"
    if n <= 35342:
        return "P4"
    if n <= 39476:
        return "P5"
    return "OTHER"


def classify_pos(line, pos):
    pv = line[pos - 1] if pos > 0 else ""
    pv2 = line[pos - 2] if pos > 1 else ""
    nx = line[pos + 1] if pos + 1 < len(line) else ""
    nx2 = line[pos + 2] if pos + 2 < len(line) else ""
    cmd = (pv in ("令", "乎")) or (pv == "叀" and nx == "令")
    agt = (nx in ("叶", "以", "率")) or (nx == "弗" and nx2 in ("其", "翦")) or (nx == "其" and nx2 == "翦")
    plc = pv in ("于", "在", "自")
    return cmd, agt, plc, (cmd or agt)


def main():
    with open(CORPUS_PATH, "r", encoding="utf-8") as fh:
        corpus = json.load(fh)

    out = []
    def emit(s=""):
        out.append(s)

    # Gather occurrences per token (excluding '□')
    tok_pieces = defaultdict(set)
    tok_name_pieces = defaultdict(set)
    tok_cmd_pieces = defaultdict(set)
    tok_agt_pieces = defaultdict(set)
    tok_plc_pieces = defaultdict(set)
    tok_occs = defaultdict(list)
    all_positions = []  # for random pseudo-character null

    for pid, lines in corpus:
        for li, line in enumerate(lines):
            for pos, tok in enumerate(line):
                if tok == "□":
                    continue
                cmd, agt, plc, nm = classify_pos(line, pos)
                tok_pieces[tok].add(pid)
                if cmd:
                    tok_cmd_pieces[tok].add(pid)
                if agt:
                    tok_agt_pieces[tok].add(pid)
                if plc:
                    tok_plc_pieces[tok].add(pid)
                if nm:
                    tok_name_pieces[tok].add(pid)
                tok_occs[tok].append((pid, li, pos, line, cmd, agt, plc, nm))
                all_positions.append((pid, nm))

    # Eligible chars: >=20 pieces (non-'□')
    eligible = []
    for tok, ps in tok_pieces.items():
        if len(ps) >= 20:
            np_cnt = len(tok_name_pieces[tok])
            ratio = np_cnt / len(ps)
            eligible.append((ratio, np_cnt, len(ps), tok))
    eligible.sort(key=lambda x: (-x[0], -x[1], x[3]))
    # Rank definition: 1 + count with strictly higher ratio
    ratios_only = [x[0] for x in eligible]
    def rank_of(ratio):
        return 1 + sum(1 for r in ratios_only if r > ratio)

    emit(f"Chars on >=20 pieces (excl '□'): {len(eligible)}")
    med = sorted(ratios_only)[len(ratios_only) // 2]
    emit(f"Median NAME ratio: {med:.4f}")
    emit("\nTop 15:")
    for ratio, nc, pc, tok in eligible[:15]:
        emit(f"  rank {rank_of(ratio):2d}: {tok:10s} {nc:2d}/{pc:3d} = {ratio:.4f}")

    emit("\nTarget & Positive Controls:")
    for tok in ("[2lep3]", "畢", "雀", "戉", "沚"):
        pc = len(tok_pieces[tok])
        nc = len(tok_name_pieces[tok])
        cc = len(tok_cmd_pieces[tok])
        ac = len(tok_agt_pieces[tok])
        plc = len(tok_plc_pieces[tok])
        ratio = nc / pc
        emit(f"  {tok:8s}: n={len(tok_occs[tok]):3d}, pieces={pc:3d}, NAME={nc:2d}/{pc:3d} ({ratio:.1%}), "
             f"CMD={cc}, AGT={ac}, PLC={plc} ({plc/pc:.1%}), rank={rank_of(ratio)}/{len(eligible)}")

    # Check tokens immediately following 沚
    zhi_next = Counter(ln[pos + 1] if pos + 1 < len(ln) else "$" for _, _, pos, ln, *_ in tok_occs["沚"])
    emit(f"  沚 next tokens (top 6): {zhi_next.most_common(6)}")

    # Negative control: 1000 random 66-piece pseudo-characters
    by_pid_pos = defaultdict(list)
    for pid, nm in all_positions:
        by_pid_pos[pid].append(nm)
    pids_list = list(by_pid_pos.keys())
    rng = random.Random(20261229)
    null_ratios = []
    for _ in range(1000):
        chosen = rng.sample(pids_list, 66)
        hits = sum(1 for p in chosen if rng.choice(by_pid_pos[p]))
        null_ratios.append(hits / 66.0)
    null_ratios.sort()
    emit(f"\nPseudo-char null (1000 draws of 66 pieces): mean={sum(null_ratios)/1000:.4f}, "
         f"97.5%={null_ratios[975]:.4f}, max={null_ratios[-1]:.4f}")

    # Error injection: mask +-2 tokens around [2lep3] with '□'
    inj_hits = 0
    for pid, li, pos, line, *_ in tok_occs["[2lep3]"]:
        masked = list(line)
        for d in (-2, -1, 1, 2):
            if 0 <= pos + d < len(masked):
                masked[pos + d] = "□"
        _, _, _, nm = classify_pos(masked, pos)
        if nm:
            inj_hits += 1
    emit(f"Error injection (mask +-2 around [2lep3]): NAME hits={inj_hits}/{len(tok_occs['[2lep3]'])}")

    # Stratum breakdown for [2lep3] (by piece)
    emit("\n[2lep3] by stratum (piece level):")
    st_pieces = defaultdict(set)
    st_nm = defaultdict(set)
    st_agt = defaultdict(set)
    st_cmd = defaultdict(set)
    st_plc = defaultdict(set)
    for pid, li, pos, line, cmd, agt, plc, nm in tok_occs["[2lep3]"]:
        st = stratum(pid)
        st_pieces[st].add(pid)
        if nm: st_nm[st].add(pid)
        if cmd: st_cmd[st].add(pid)
        if agt: st_agt[st].add(pid)
        if plc: st_plc[st].add(pid)
    for st in ("P1", "P1a", "P2", "P3", "P4", "P5", "HD", "OTHER"):
        if st_pieces[st]:
            emit(f"  {st:5s}: pieces={len(st_pieces[st]):2d}, NAME={len(st_nm[st]):2d}, "
                 f"CMD={len(st_cmd[st]):2d}, AGT={len(st_agt[st]):2d}, PLC={len(st_plc[st]):2d}")

    # Deduplication check (reliability.py-style: max 1 line/piece, drop if >=60% char overlap with kept)
    # Use the occurrence lines of [2lep3]
    seen_piece = set()
    kept_sets = []
    dedup_stats = Counter()
    dedup_n = 0
    for pid, li, pos, line, cmd, agt, plc, nm in tok_occs["[2lep3]"]:
        if pid in seen_piece:
            continue
        cset = {t for t in line if t not in ("□",)}
        if not cset:
            continue
        dup = False
        for prev in kept_sets:
            if len(cset & prev) >= 0.6 * len(cset | prev):
                dup = True
                break
        if dup:
            continue
        seen_piece.add(pid)
        kept_sets.append(cset)
        dedup_n += 1
        if nm: dedup_stats["NAME"] += 1
        if cmd: dedup_stats["CMD"] += 1
        if agt: dedup_stats["AGT"] += 1
        if plc: dedup_stats["PLC"] += 1
    emit(f"\nDedup check (1 line/piece, Jaccard >=60%): kept={dedup_n}, "
         f"NAME={dedup_stats['NAME']} ({dedup_stats['NAME']/dedup_n:.1%}), "
         f"CMD={dedup_stats['CMD']}, AGT={dedup_stats['AGT']}, PLC={dedup_stats['PLC']}")

    # Check quoted inscriptions
    emit("\nQuoted Inscriptions Check:")
    by_pid = {pid: lines for pid, lines in corpus}
    for pid in ("H177", "H5459", "H5463", "H24116", "H118", "H578", "H6634", "H6629",
                "H5567", "H95", "H32107", "H33278", "H32700", "H8111", "HD450", "HD252", "HD451"):
        hits = ["「" + "".join(ln) + "」" for ln in by_pid.get(pid, []) if "[2lep3]" in ln]
        emit(f"  {pid:6s}: {' | '.join(hits[:4])}")

    with open(OUT_PATH, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
