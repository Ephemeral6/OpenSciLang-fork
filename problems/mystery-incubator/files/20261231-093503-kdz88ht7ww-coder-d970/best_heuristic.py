"""Proto-Elamite arithmetic reconciliation heuristic (v2).

Implements exact rational arithmetic (fractions.Fraction) over complete
Proto-Elamite numerical systems (D, C, S, B including fractional C units
N30C=1/30, N30D=1/60, N39C=1/120, N29B=1/20, decimal N23=100, N08A=1/2,
N02=1, N51G/N54G, and @b/@c variants), compound-logogram stripping so
numerals inside |...| do not corrupt sums, canonical radix validation on
totals, unknown-break guards, reverse continuation/reset detection,
sub-label multi-line partitioning, commodity-grouped reconciliation
(exact and base M-sign), anchored contiguous section summation, @b
subsystem & embedded-rate ration reconciliation, and mixed-system
C-fraction subset reconciliation.
"""
from collections import Counter
from fractions import Fraction
import re

NUM_RE = re.compile(r"(\d+)\((N\d+[A-Za-z0-9~@]*)\)")
PIPE_RE = re.compile(r"\|[^|]*\|")
EMB_RATE_RE = re.compile(r"\|[^|]*\+(\d+)\((N\d+[A-Za-z0-9~]*)\)\|")
LINE_PREFIX_RE = re.compile(r"^\s*\d+[A-Za-z']*(?:\.[A-Za-z0-9']+)*\.\s*")
SUBLABEL_RE = re.compile(r"^\s*\d+'?\.([A-Za-z]+)\d*\.")
REV_RESET_RE = re.compile(r"^\s*1['.]")
PRIME_LINE_RE = re.compile(r"^\s*\d+'")
UNKNOWN_N_RE = re.compile(r"(?:\bn\(|\[n\]|(?:^|\s)n(?:\s|$)|(?:^|\s)x(?:\s|$))")

SYSTEMS = {
    "D": {
        "N08A": Fraction(1, 2),
        "N01": Fraction(1),
        "N02": Fraction(1),
        "N14": Fraction(10),
        "N23": Fraction(100),
        "N48": Fraction(100),
        "N51": Fraction(1000),
        "N51G": Fraction(1000),
        "N54": Fraction(10000),
        "N54G": Fraction(5000),
    },
    "C": {
        "N39C": Fraction(1, 120),
        "N30D": Fraction(1, 60),
        "N30C": Fraction(1, 30),
        "N29B": Fraction(1, 20),
        "N24": Fraction(1, 10),
        "N39B": Fraction(1, 5),
        "N01": Fraction(1),
        "N14": Fraction(6),
        "N45": Fraction(60),
        "N34": Fraction(180),
        "N48": Fraction(1800),
        "N46": Fraction(18000),
    },
    "S": {
        "N08A": Fraction(1, 2),
        "N01": Fraction(1),
        "N02": Fraction(1),
        "N14": Fraction(10),
        "N34": Fraction(60),
        "N48": Fraction(600),
        "N45": Fraction(3600),
    },
    "B": {
        "N08A": Fraction(1, 2),
        "N01": Fraction(1),
        "N02": Fraction(1),
        "N14": Fraction(10),
        "N34": Fraction(60),
        "N51": Fraction(120),
        "N54": Fraction(1200),
    },
}

C_FRAC_SIGNS = {"N39C", "N30D", "N30C", "N29B", "N24", "N39B"}
GENERIC_ANCHORS = {"M157", "M388", "M218", "M387"}
UNIT_RATIONS = (
    Fraction(1, 120),  # 1(N39C)
    Fraction(1, 60),   # 1(N30D)
    Fraction(1, 30),   # 1(N30C)
    Fraction(1, 20),   # 1(N29B)
    Fraction(1, 15),   # 2(N30C)
    Fraction(1, 10),   # 1(N24)
    Fraction(1, 5),    # 1(N39B)
)


def norm_sign(sign: str) -> str:
    sign = sign.split("~")[0].split("@")[0]
    if sign == "N1":
        return "N01"
    return sign


def after_comma(line: str) -> str:
    return line.split(",", 1)[1] if "," in line else line


def has_unknown_num_break(line: str) -> bool:
    part = after_comma(line)
    if "..." in part:
        return True
    return bool(UNKNOWN_N_RE.search(part))


def extract_line_nums(line: str) -> list[tuple[int, str]]:
    cleaned = PIPE_RE.sub("", line)
    return [(int(m.group(1)), norm_sign(m.group(2))) for m in NUM_RE.finditer(cleaned)]


def extract_line_nums_raw(line: str) -> list[tuple[int, str]]:
    cleaned = PIPE_RE.sub("", line)
    return [(int(m.group(1)), m.group(2)) for m in NUM_RE.finditer(cleaned)]


def extract_before_comma_tokens(line: str) -> list[str]:
    if "," not in line:
        return []
    part = line.split(",", 1)[0]
    part = LINE_PREFIX_RE.sub("", part)
    part = re.sub(r"[#?\[\]!]", "", part)
    return [tok for tok in part.split() if tok and tok not in ("x", "...")]


def extract_sublabel(line: str) -> str | None:
    m = SUBLABEL_RE.match(line)
    return m.group(1).lower() if m else None


def base_m(tok: str) -> str:
    return tok.split("~")[0]


def has_carry_or_multi(
    obv_toks: list[tuple[int, str]], rev_toks: list[tuple[int, str]]
) -> bool:
    if len(obv_toks) >= 3:
        return True
    obv_signs: Counter[str] = Counter()
    for c, s in obv_toks:
        obv_signs[s] += c
    rev_signs: Counter[str] = Counter()
    for c, s in rev_toks:
        rev_signs[s] += c
    return obv_signs != rev_signs


def split_atb(lines: list[str]) -> tuple[list[tuple[int, str]], list[tuple[int, str]]]:
    plain: list[tuple[int, str]] = []
    atb: list[tuple[int, str]] = []
    for ln in lines:
        for cnt, raw in extract_line_nums_raw(ln):
            s = norm_sign(raw)
            if "@b" in raw:
                atb.append((cnt, s))
            else:
                plain.append((cnt, s))
    return plain, atb


def is_valid_total_line(toks: list[tuple[int, str]], sname: str) -> bool:
    if sname == "C":
        for c, s in toks:
            if s == "N01" and c >= 6:
                return False
            if s == "N39B" and c >= 5:
                return False
            if s == "N24" and c >= 2:
                return False
            if s == "N30C" and c >= 3:
                return False
    elif sname == "S":
        for c, s in toks:
            if s == "N14" and c >= 6:
                return False
    elif sname == "B":
        for c, s in toks:
            if s == "N14" and c >= 6:
                return False
            if s == "N34" and c >= 2:
                return False
    return True


def eval_sys(toks: list[tuple[int, str]], sname: str) -> Fraction | None:
    if not toks:
        return None
    mapping = SYSTEMS[sname]
    total = Fraction(0)
    for cnt, sign in toks:
        if sign not in mapping:
            return None
        total += cnt * mapping[sign]
    return total


def eval_lines_match(
    obv_toks: list[tuple[int, str]], rev_lines: list[str]
) -> tuple[str | None, Fraction | None]:
    rev_toks = [x for ln in rev_lines for x in extract_line_nums(ln)]
    if not obv_toks or not rev_toks:
        return None, None
    for sname in ("D", "C", "S", "B"):
        if not all(is_valid_total_line(extract_line_nums(ln), sname) for ln in rev_lines):
            continue
        ov = eval_sys(obv_toks, sname)
        rv = eval_sys(rev_toks, sname)
        if ov is not None and rv is not None and ov > 0 and ov == rv:
            return sname, ov
    return None, None


def _result(
    balanced: bool,
    nontrivial: bool,
    system: str,
    obv_tot: float,
    rev_tot: float,
    rule_desc: str,
) -> dict:
    return {
        "balanced": balanced,
        "nontrivial": nontrivial,
        "system": system,
        "obverse_total": obv_tot,
        "reverse_total": rev_tot,
        "rule_desc": rule_desc,
    }


def reconcile_tablet(obverse_lines: list[str], reverse_lines: list[str]) -> dict:
    obv_all = [x for ln in obverse_lines for x in extract_line_nums(ln)]
    rev_all = [x for ln in reverse_lines for x in extract_line_nums(ln)]
    if not obv_all or not rev_all:
        return _result(False, False, "none", 0.0, 0.0, "missing numerals")

    rev_has_break = any(has_unknown_num_break(ln) for ln in reverse_lines)

    # Detect reverse line-number reset (continuation entries on reverse before total block 1.)
    reset_idx = None
    for idx in range(1, len(reverse_lines)):
        if REV_RESET_RE.match(reverse_lines[idx]):
            reset_idx = idx

    # 1. Straight sum across all lines (when reverse has no unknown breaks and no continuation reset)
    if not rev_has_break and reset_idx is None:
        sname, ov = eval_lines_match(obv_all, reverse_lines)
        if sname == "C" and len(reverse_lines) >= 2:
            has_c_evidence = any(
                s in C_FRAC_SIGNS or s == "N45" for _, s in obv_all + rev_all
            ) or any("M288" in ln or "M297" in ln for ln in reverse_lines)
            if not has_c_evidence:
                sname, ov = None, None
        if sname is not None and ov is not None:
            nontrivial = (len(obv_all) >= 2) or (obv_all != rev_all)
            val = float(ov)
            return _result(
                True, nontrivial, sname, val, val, f"single-system {sname} straight sum"
            )

    # 2. Reverse continuation entries followed by line-number reset to 1. (total block)
    if reset_idx is not None:
        tot_lines = reverse_lines[reset_idx:]
        if not any(has_unknown_num_break(ln) for ln in tot_lines):
            ent_toks = [
                x
                for ln in (obverse_lines + reverse_lines[:reset_idx])
                for x in extract_line_nums(ln)
            ]
            sname, ov = eval_lines_match(ent_toks, tot_lines)
            if sname is not None and ov is not None and len(ent_toks) >= 2:
                val = float(ov)
                return _result(
                    True, True, sname, val, val, f"reverse-continuation + reset {sname} sum"
                )

    # 3. Sub-label partitioned reconciliation (.a., .b., .A., .B., including multi-line rev sub-labels)
    obv_sub_groups: dict[str, list[int]] = {}
    for oi, oln in enumerate(obverse_lines):
        sl = extract_sublabel(oln)
        if sl is not None and extract_line_nums(oln):
            obv_sub_groups.setdefault(sl, []).append(oi)
    if len(obv_sub_groups) >= 2:
        rev_sub_groups: dict[str, list[str]] = {}
        for rln in reverse_lines:
            rsl = extract_sublabel(rln)
            if rsl is not None and extract_line_nums(rln):
                rev_sub_groups.setdefault(rsl, []).append(rln)
        matched_sl = []
        used_sls: set[str] = set()
        # First match grouped reverse sub-labels (e.g. 1.a1 + 1.a2 -> *.a)
        for sl, rlines in rev_sub_groups.items():
            if sl in obv_sub_groups and len(obv_sub_groups[sl]) >= 2:
                if any(has_unknown_num_break(l) for l in rlines):
                    continue
                sub_toks = [
                    x for oi in obv_sub_groups[sl] for x in extract_line_nums(obverse_lines[oi])
                ]
                sname, ov = eval_lines_match(sub_toks, rlines)
                if sname is not None and ov is not None:
                    matched_sl.append((sl, sname, ov))
                    used_sls.add(sl)
        # Also match unlabelled reverse lines to obverse sub-label groups via shared M-sign
        for rln in reverse_lines:
            rtoks = extract_line_nums(rln)
            if not rtoks or has_unknown_num_break(rln):
                continue
            rsl = extract_sublabel(rln)
            if rsl is not None and rsl in used_sls:
                continue
            rsigns = {base_m(s) for s in extract_before_comma_tokens(rln)}
            for sl, oidxs in obv_sub_groups.items():
                if sl in used_sls or len(oidxs) < 2:
                    continue
                osigns = {
                    base_m(s)
                    for oi in oidxs
                    for s in extract_before_comma_tokens(obverse_lines[oi])
                }
                if rsl != sl and not (rsigns & osigns):
                    continue
                sub_toks = [
                    x for oi in oidxs for x in extract_line_nums(obverse_lines[oi])
                ]
                sname, ov = eval_lines_match(sub_toks, [rln])
                if sname is not None and ov is not None and (
                    rsl == sl or has_carry_or_multi(sub_toks, rtoks)
                ):
                    matched_sl.append((sl, sname, ov))
                    used_sls.add(sl)
                    break
        if matched_sl:
            tot = float(sum(m[2] for m in matched_sl))
            syss = "+".join(sorted({m[1] for m in matched_sl}))
            return _result(
                True,
                True,
                syss,
                tot,
                tot,
                f"sub-label grouped reconciliation ({len(matched_sl)} groups)",
            )

    # 4. Commodity-grouped reverse lines (exact trailing sign, then base M-sign)
    matched_rev = []
    for rln in reverse_lines:
        rtoks = extract_line_nums(rln)
        if not rtoks or has_unknown_num_break(rln):
            continue
        rsigns = extract_before_comma_tokens(rln)
        if not rsigns:
            continue
        for mode in ("exact_last", "base_last"):
            key = rsigns[-1] if mode == "exact_last" else base_m(rsigns[-1])
            sub_idx = []
            for oi, oln in enumerate(obverse_lines):
                if not extract_line_nums(oln):
                    continue
                osigns = extract_before_comma_tokens(oln)
                if not osigns:
                    continue
                if (mode == "exact_last" and osigns[-1] == key) or (
                    mode == "base_last" and base_m(osigns[-1]) == key
                ):
                    sub_idx.append(oi)
            if len(sub_idx) >= 2:
                sub_toks = [
                    x for oi in sub_idx for x in extract_line_nums(obverse_lines[oi])
                ]
                sname, ov = eval_lines_match(sub_toks, [rln])
                if sname is not None and ov is not None and (
                    len(sub_idx) >= 3 or has_carry_or_multi(sub_toks, rtoks)
                ):
                    matched_rev.append((key, sname, ov, len(sub_idx)))
                    break
    if len(matched_rev) >= 2:
        tot = float(sum(m[2] for m in matched_rev))
        syss = "+".join(sorted({m[1] for m in matched_rev}))
        return _result(
            True,
            True,
            syss,
            tot,
            tot,
            f"commodity-grouped multi-line ({len(matched_rev)} groups)",
        )
    if len(matched_rev) == 1:
        key, sname, ov, cnt = matched_rev[0]
        if (cnt >= 3 and ov >= 5) or (
            len(reverse_lines) >= 2 and cnt >= 2
        ):
            val = float(ov)
            return _result(
                True, True, sname, val, val, f"commodity-grouped match ({key}, n={cnt})"
            )

    # 5. Contiguous section block anchored by non-generic reverse header/commodity signs
    for rln in reverse_lines:
        rtoks = extract_line_nums(rln)
        if not rtoks or has_unknown_num_break(rln):
            continue
        rsigns = extract_before_comma_tokens(rln)
        if not rsigns:
            continue
        if len(rsigns) == 1 and base_m(rsigns[0]) in GENERIC_ANCHORS:
            continue
        r_set = set(rsigns)
        anchors = [
            oi
            for oi, oln in enumerate(obverse_lines)
            if r_set.issubset(set(extract_before_comma_tokens(oln)))
        ]
        if len(anchors) == 1:
            start = anchors[0]
            other_rev_signs = {
                s
                for rl2 in reverse_lines
                if rl2 != rln
                for s in extract_before_comma_tokens(rl2)
            }
            for end in range(start + 3, len(obverse_lines) + 1):
                sub_toks = [
                    x for ln in obverse_lines[start:end] for x in extract_line_nums(ln)
                ]
                if len(sub_toks) < 3:
                    continue
                sname, ov = eval_lines_match(sub_toks, [rln])
                if sname is not None and ov is not None and ov >= 2 and has_carry_or_multi(
                    sub_toks, rtoks
                ):
                    if end == len(obverse_lines):
                        val = float(ov)
                        return _result(
                            True, True, sname, val, val, f"anchored section sum ({sname})"
                        )
                    next_signs = set(extract_before_comma_tokens(obverse_lines[end]))
                    if next_signs & other_rev_signs:
                        val = float(ov)
                        return _result(
                            True,
                            True,
                            sname,
                            val,
                            val,
                            f"anchored section-boundary sum ({sname})",
                        )

    # 6. @b subsystem reconciliation & embedded-rate ration multiplication (|...+1(Nxx)|)
    if not rev_has_break:
        _, ob_atb = split_atb(obverse_lines)
        _, rb_atb = split_atb(reverse_lines)
        if len(ob_atb) >= 2 and rb_atb:
            for sname in ("C", "D", "S", "B"):
                if not is_valid_total_line(rb_atb, sname):
                    continue
                ovb = eval_sys(ob_atb, sname)
                rvb = eval_sys(rb_atb, sname)
                if ovb is not None and rvb is not None and ovb > 0 and ovb == rvb and has_carry_or_multi(
                    ob_atb, rb_atb
                ):
                    val = float(ovb)
                    return _result(
                        True, True, f"{sname}@b", val, val, f"@b subsystem {sname} sum"
                    )
        for mode in ("atb_only", "all"):
            tot = Fraction(0)
            n_used = 0
            ok = True
            for ln in obverse_lines:
                toks_raw = extract_line_nums_raw(ln)
                if not toks_raw:
                    continue
                if mode == "atb_only" and not all("@b" in r for _, r in toks_raw):
                    continue
                toks = [(c, norm_sign(r)) for c, r in toks_raw]
                em = EMB_RATE_RE.search(ln)
                if em:
                    rc, rs = int(em.group(1)), norm_sign(em.group(2))
                    rate = SYSTEMS["C"].get(rs)
                    cnt_val = eval_sys(toks, "D")
                    if rate is not None and cnt_val is not None:
                        tot += cnt_val * rc * rate
                        n_used += 1
                        continue
                if any(s in C_FRAC_SIGNS for _, s in toks):
                    v = eval_sys(toks, "C")
                    if v is not None:
                        tot += v
                        n_used += 1
                        continue
                ok = False
                break
            if ok and n_used >= 2 and tot > 0:
                rt = rb_atb if mode == "atb_only" else rev_all
                if rt and is_valid_total_line(rt, "C"):
                    rv = eval_sys(rt, "C")
                    if rv is not None and rv == tot:
                        val = float(tot)
                        return _result(
                            True,
                            True,
                            "C",
                            val,
                            val,
                            f"embedded-rate ration multiplication ({mode})",
                        )

    # 7. Mixed-system tablet: C-fraction obverse lines summing to single intact C reverse total
    if len(reverse_lines) == 1 and not rev_has_break:
        rtoks = extract_line_nums(reverse_lines[0])
        if any(s in C_FRAC_SIGNS for _, s in rtoks) and is_valid_total_line(rtoks, "C"):
            c_lines = [
                oln
                for oln in obverse_lines
                if any(s in C_FRAC_SIGNS for _, s in extract_line_nums(oln))
            ]
            obv_num_lines = [oln for oln in obverse_lines if extract_line_nums(oln)]
            if 2 <= len(c_lines) < len(obv_num_lines):
                c_toks = [x for oln in c_lines for x in extract_line_nums(oln)]
                ov = eval_sys(c_toks, "C")
                rv = eval_sys(rtoks, "C")
                if ov is not None and rv is not None and ov > 0 and ov == rv:
                    val = float(ov)
                    return _result(
                        True, True, "C", val, val, "mixed-system C-fraction subset sum"
                    )

    # 7b. Simultaneous D+C dual-system partition across multi-line reverse
    if len(reverse_lines) >= 2 and not rev_has_break:
        c_lines = [
            ln
            for ln in obverse_lines
            if any(s in C_FRAC_SIGNS or s == "N45" for _, s in extract_line_nums(ln))
        ]
        d_lines = [ln for ln in obverse_lines if extract_line_nums(ln) and ln not in c_lines]
        if len(c_lines) >= 2 and len(d_lines) >= 2:
            cv = eval_sys([x for ln in c_lines for x in extract_line_nums(ln)], "C")
            dv = eval_sys([x for ln in d_lines for x in extract_line_nums(ln)], "D")
            if cv is not None and dv is not None and cv > 0 and dv > 0:
                c_hit = any(
                    is_valid_total_line(extract_line_nums(rln), "C")
                    and eval_sys(extract_line_nums(rln), "C") == cv
                    for rln in reverse_lines
                )
                d_hit = any(
                    eval_sys(extract_line_nums(rln), "D") == dv for rln in reverse_lines
                )
                if c_hit and d_hit:
                    tot = float(cv + dv)
                    return _result(
                        True, True, "D+C", tot, tot, "simultaneous dual-system D+C partition"
                    )

    # 7c. Uniform Proto-Elamite unit-ration multiplication (pure D worker counts * unit rate = C M297/M288 total)
    if (
        not any(has_unknown_num_break(ln) for ln in obverse_lines)
        and not any(s in C_FRAC_SIGNS for _, s in obv_all)
    ):
        obv_num_lines = [ln for ln in obverse_lines if extract_line_nums(ln)]
        if len(obv_num_lines) >= 3:
            ov_d = eval_sys(obv_all, "D")
            if ov_d is not None and ov_d >= 5:
                for rln in reverse_lines:
                    if has_unknown_num_break(rln):
                        continue
                    if not ("M297" in rln or "M288" in rln):
                        continue
                    rtoks = extract_line_nums(rln)
                    if (
                        len(rtoks) >= 2
                        and any(s in C_FRAC_SIGNS for _, s in rtoks)
                        and is_valid_total_line(rtoks, "C")
                    ):
                        rv_c = eval_sys(rtoks, "C")
                        if rv_c is not None and rv_c > 0:
                            for rate in UNIT_RATIONS:
                                if ov_d * rate == rv_c:
                                    val = float(rv_c)
                                    return _result(
                                        True,
                                        True,
                                        "D->C",
                                        val,
                                        val,
                                        f"uniform Proto-Elamite ration rate ({rate})",
                                    )

    # 7d. Reverse continuation without explicit reset: final intact reverse line sums obverse + rev[:-1]
    if len(reverse_lines) >= 2 and reset_idx is None and not has_unknown_num_break(reverse_lines[-1]):
        last_rtoks = extract_line_nums(reverse_lines[-1])
        if len(last_rtoks) >= 2:
            ent_toks = [
                x
                for ln in (obverse_lines + reverse_lines[:-1])
                for x in extract_line_nums(ln)
            ]
            if len(ent_toks) >= 3:
                sname, ov = eval_lines_match(ent_toks, [reverse_lines[-1]])
                if sname is not None and ov is not None and has_carry_or_multi(
                    ent_toks, last_rtoks
                ):
                    val = float(ov)
                    return _result(
                        True,
                        True,
                        sname,
                        val,
                        val,
                        f"reverse-continuation tail total ({sname})",
                    )

    # 8. Strict straight sum with broken reverse ONLY when obverse is intact (no breaks/primes)
    #    and reverse has >=2 numeral tokens with carry/multi-token convergence
    if rev_has_break and reset_idx is None:
        obv_intact = (
            not any(has_unknown_num_break(ln) for ln in obverse_lines)
            and not PRIME_LINE_RE.match(obverse_lines[0])
            and len(obv_all) >= 3
        )
        if obv_intact and len(rev_all) >= 2:
            sname, ov = eval_lines_match(obv_all, reverse_lines)
            if sname is not None and ov is not None and ov >= 5 and has_carry_or_multi(
                obv_all, rev_all
            ):
                val = float(ov)
                return _result(
                    True,
                    True,
                    sname,
                    val,
                    val,
                    f"intact-obverse {sname} sum matching partial reverse",
                )

    return _result(False, False, "none", 0.0, 0.0, "unbalanced")
