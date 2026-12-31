"""Proto-Elamite multi-line ledger, herd taxonomy, section-header, C-fraction complement,
and N02 dual-channel reconciliation rules.

All rules are pure explicit symbolic/metrological logic (no ML/NN/weights) with strict
structural verification designed for zero false positives on mismatched tablet pairs.
"""
from fractions import Fraction
from typing import Any

# Dahl (2005) Animal Husbandry in Susa: small-cattle (caprine) herd taxonomy
# M346 = generic sheep/small cattle, M367 = male goat, M369 = female caprine/lamb
CAPRINE_HERD_SIGNS = {"M346", "M367", "M369"}


def reconcile_multirev_commodity_ledger(
    obverse_lines: list[str],
    reverse_lines: list[str],
    reset_idx: int | None,
    h: Any,
) -> dict | None:
    """Multi-line reverse commodity ledger reconciliation.

    Verifies tablets where >=3 intact reverse lines each match their exact obverse
    commodity group (using ANY non-generic base_m token on the reverse line, not only
    the trailing sign), with >=1 nontrivial group (>=2 obverse lines with carry).
    """
    splits = (
        [
            (obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:]),
            (obverse_lines, reverse_lines),
        ]
        if reset_idx is not None
        else [(obverse_lines, reverse_lines)]
    )
    for ent_lines, tot_lines in splits:
        if len(tot_lines) < 3:
            continue
        matches = []
        for ri, rln in enumerate(tot_lines):
            if h.has_unknown_num_break(rln):
                continue
            rtoks = h.extract_line_nums(rln)
            if not rtoks:
                continue
            rkeys = [
                h.base_m(s)
                for s in h.extract_before_comma_tokens(rln)
                if h.base_m(s) not in h.GENERIC_ANCHORS
            ]
            best = None
            seen_k: set[str] = set()
            for key in rkeys:
                if key in seen_k:
                    continue
                seen_k.add(key)
                olns = [
                    ln
                    for ln in ent_lines
                    if h.extract_line_nums(ln)
                    and key in [h.base_m(s) for s in h.extract_before_comma_tokens(ln)]
                ]
                if not olns or any(h.has_unknown_num_break(ln) for ln in olns):
                    continue
                otoks = [x for ln in olns for x in h.extract_line_nums(ln)]
                sname, ov = h.eval_lines_match(otoks, [rln], olns)
                if sname is not None and ov is not None:
                    if sname == "C" and not h.has_c_evidence_lines(
                        otoks + rtoks, olns + [rln]
                    ):
                        continue
                    is_nt = (
                        len(olns) >= 2
                        and h.has_carry_or_multi(otoks, rtoks)
                        and (ov >= 10 or len(rtoks) >= 2 or h._has_c_frac_carry(sname, otoks, rtoks))
                    )
                    cand = (is_nt, len(olns), key, sname, ov)
                    if best is None or cand > best:
                        best = cand
            if best is not None:
                matches.append((ri, best))
        n_nt = sum(1 for _, b in matches if b[0])
        if len(matches) >= 3 and n_nt >= 1:
            tot = float(sum(b[4] for _, b in matches))
            syss = "+".join(sorted({b[3] for _, b in matches}))
            return h._result(
                True,
                True,
                syss,
                tot,
                tot,
                f"multi-line commodity ledger ({len(matches)} lines, {n_nt} carried sums)",
            )
    return None


def reconcile_caprine_herd(
    obverse_lines: list[str],
    reverse_lines: list[str],
    reset_idx: int | None,
    h: Any,
) -> dict | None:
    """Proto-Elamite caprine/small-cattle herd reconciliation (M346 + M367 + M369).

    Fires when an intact multi-token reverse line carries >=2 caprine herd signs
    (e.g. 'M346 M369') and equals the exact sum of >=3 intact obverse lines whose
    trailing commodity sign belongs to CAPRINE_HERD_SIGNS (with carry).
    """
    splits = (
        [
            (obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:]),
            (obverse_lines, reverse_lines),
        ]
        if reset_idx is not None
        else [(obverse_lines, reverse_lines)]
    )
    for ent_lines, tot_lines in splits:
        for rln in tot_lines:
            if h.has_unknown_num_break(rln):
                continue
            rtoks = h.extract_line_nums(rln)
            if len(rtoks) < 2:
                continue
            rsigns = {h.base_m(s) for s in h.extract_before_comma_tokens(rln)}
            if len(rsigns & CAPRINE_HERD_SIGNS) < 2:
                continue
            hlns = [
                ln
                for ln in ent_lines
                if h.extract_line_nums(ln)
                and h.extract_before_comma_tokens(ln)
                and h.base_m(h.extract_before_comma_tokens(ln)[-1]) in CAPRINE_HERD_SIGNS
            ]
            # Reject if any broken obverse line is tagged with a caprine herd sign
            herd_has_brk = any(
                h.has_true_num_break(ln)
                and h.extract_before_comma_tokens(ln)
                and h.base_m(h.extract_before_comma_tokens(ln)[-1]) in CAPRINE_HERD_SIGNS
                for ln in ent_lines
            )
            if herd_has_brk or len(hlns) < 3 or any(h.has_unknown_num_break(ln) for ln in hlns):
                continue
            htoks = [x for ln in hlns for x in h.extract_line_nums(ln)]
            sname, ov = h.eval_lines_match(htoks, [rln], hlns)
            if (
                sname is not None
                and ov is not None
                and ov >= 10
                and h.has_carry_or_multi(htoks, rtoks)
            ):
                if sname == "C" and not h.has_c_evidence_lines(htoks + rtoks, hlns + [rln]):
                    continue
                val = float(ov)
                return h._result(
                    True,
                    True,
                    sname,
                    val,
                    val,
                    f"caprine herd taxonomy sum ({sname}, n={len(hlns)})",
                )
    return None


def reconcile_header_preceded_section(
    obverse_lines: list[str],
    reverse_lines: list[str],
    h: Any,
) -> dict | None:
    """Header-line-preceded section block reconciliation.

    In multi-section Proto-Elamite accounts, a numeral-less reverse line rev[ri-1]
    may record the administrative section header (uniquely matching one obverse line st),
    followed immediately by rev[ri] carrying the commodity total of the contiguous intact
    obverse section obv[st:ed] (bounded by end-of-obverse or the next section start).
    """
    if len(reverse_lines) < 2:
        return None
    for ri in range(1, len(reverse_lines)):
        rprev, rln = reverse_lines[ri - 1], reverse_lines[ri]
        if h.extract_line_nums(rprev) or h.has_unknown_num_break(rln):
            continue
        rtoks = h.extract_line_nums(rln)
        if len(rtoks) < 2:
            continue
        pkeys = {h.base_m(s) for s in h.extract_before_comma_tokens(rprev)} - h.GENERIC_ANCHORS
        if not pkeys:
            continue
        rkeys = {h.base_m(s) for s in h.extract_before_comma_tokens(rln)} - h.GENERIC_ANCHORS
        if not rkeys:
            continue
        anchors = [
            oi
            for oi, oln in enumerate(obverse_lines)
            if pkeys & {h.base_m(s) for s in h.extract_before_comma_tokens(oln)}
        ]
        if len(anchors) != 1:
            continue
        st = anchors[0]
        start_signs = {h.base_m(s) for s in h.extract_before_comma_tokens(obverse_lines[st])} - h.GENERIC_ANCHORS
        other_rev_signs = {
            h.base_m(s)
            for rj, rl2 in enumerate(reverse_lines)
            if rj not in (ri - 1, ri)
            for s in h.extract_before_comma_tokens(rl2)
        } - h.GENERIC_ANCHORS
        for ed in range(st + 2, len(obverse_lines) + 1):
            seg = obverse_lines[st:ed]
            if any(h.has_true_num_break(ln) for ln in seg):
                break
            seg_keys = {
                h.base_m(s) for ln in seg for s in h.extract_before_comma_tokens(ln)
            } - h.GENERIC_ANCHORS
            if not (rkeys & seg_keys):
                continue
            # Section must end at obverse boundary or immediately before a new section boundary
            boundary_ok = ed == len(obverse_lines)
            if not boundary_ok:
                nxt_signs = {
                    h.base_m(s) for s in h.extract_before_comma_tokens(obverse_lines[ed])
                } - h.GENERIC_ANCHORS
                if (nxt_signs & other_rev_signs) or (nxt_signs & start_signs):
                    boundary_ok = True
            if not boundary_ok:
                continue
            otoks = [x for ln in seg for x in h.extract_line_nums(ln)]
            sname, ov = h.eval_lines_match(otoks, [rln], seg)
            if (
                sname is not None
                and ov is not None
                and ov >= 10
                and h.has_carry_or_multi(otoks, rtoks)
            ):
                if sname == "C" and not h.has_c_evidence_lines(otoks + rtoks, seg + [rln]):
                    continue
                val = float(ov)
                return h._result(
                    True,
                    True,
                    sname,
                    val,
                    val,
                    f"header-preceded section sum ({sname}, obv[{st}:{ed}])",
                )
    return None


def reconcile_complementary_cfrac(
    obverse_lines: list[str],
    reverse_lines: list[str],
    reset_idx: int | None,
    h: Any,
) -> dict | None:
    """Complementary C-fraction channel partition on multi-line reverses.

    When a mixed-system tablet has a multi-line reverse (with or without 1. reset)
    and another reverse line explicitly tags a non-grain commodity ek (>=2 C-frac entries),
    excluding ek (and optionally isolating the plain channel on @b-mixed tablets) yields
    an exact carried C-fraction sum matching an intact reverse total line.
    """
    splits = (
        [
            (obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:]),
            (obverse_lines, reverse_lines),
        ]
        if reset_idx is not None
        else [(obverse_lines, reverse_lines)]
    )
    for ent_lines, tot_lines in splits:
        if len(tot_lines) < 2:
            continue
        c_ent = [
            ln
            for ln in ent_lines
            if h.extract_line_nums(ln)
            and any(s in h.C_FRAC_SIGNS for _, s in h.extract_line_nums(ln))
        ]
        if len(c_ent) < 3 or any(h.has_unknown_num_break(ln) for ln in c_ent):
            continue
        has_atb = any("@b" in ln for ln in c_ent)
        for ri, rln in enumerate(tot_lines):
            if h.has_unknown_num_break(rln):
                continue
            rtoks = h.extract_line_nums(rln)
            if len(rtoks) < 2 or not h.is_valid_total_line(rtoks, "C"):
                continue
            if not (any(s in h.C_FRAC_SIGNS for _, s in rtoks) or h.has_rev_grain_marker(rln)):
                continue
            rv = h.eval_sys(rtoks, "C")
            if rv is None or rv <= 0:
                continue
            r_own = {h.base_m(s) for s in h.extract_before_comma_tokens(rln)} - h.GENERIC_ANCHORS
            other_keys: set[str] = set()
            for rj, rln2 in enumerate(tot_lines):
                if rj == ri:
                    continue
                sg2 = h.extract_before_comma_tokens(rln2)
                if sg2:
                    k2 = h.base_m(sg2[-1])
                    if k2 not in h.GENERIC_ANCHORS and k2 not in r_own:
                        other_keys.add(k2)
            for ek in sorted(other_keys):
                modes = (False, True) if has_atb else (False,)
                for drop_atb in modes:
                    kept_toks: list[tuple[int, str]] = []
                    n_kept = 0
                    n_excl = 0
                    for ln in c_ent:
                        sg = h.extract_before_comma_tokens(ln)
                        if sg and h.base_m(sg[-1]) == ek:
                            n_excl += 1
                            continue
                        if drop_atb:
                            pl, _ = h.split_atb([ln])
                            if pl:
                                kept_toks.extend(pl)
                                n_kept += 1
                        else:
                            kept_toks.extend(h.extract_line_nums(ln))
                            n_kept += 1
                    if n_excl >= 2 and n_kept >= 3:
                        ov = h.eval_sys(kept_toks, "C")
                        if ov is not None and ov == rv and h.has_carry_or_multi(kept_toks, rtoks):
                            val = float(ov)
                            ch = " plain-channel" if drop_atb else ""
                            return h._result(
                                True,
                                True,
                                "C",
                                val,
                                val,
                                f"complementary C-fraction{ch} partition (excl {ek}, n={n_kept})",
                            )
    return None


def reconcile_n02_dual_channel(
    obverse_lines: list[str],
    reverse_lines: list[str],
    reset_idx: int | None,
    rev_has_break: bool,
    h: Any,
) -> dict | None:
    """Simultaneous N02 sub-channel and (N01+N02) total verification on an intact 2-line reverse.

    Strictly requires len(reverse_lines) == 2, no reverse breaks, no reset, >=2 N02 tokens
    and >=3 non-N02 tokens on obverse, with one reverse line (len>=2, carry) equaling
    sum(N01+N02) and the other equaling sum(N02).
    """
    if reset_idx is not None or rev_has_break or len(reverse_lines) != 2:
        return None
    n02_toks = [(c, s) for ln in obverse_lines for c, s in h.extract_line_nums(ln) if s == "N02"]
    other_toks = [(c, s) for ln in obverse_lines for c, s in h.extract_line_nums(ln) if s != "N02"]
    if len(n02_toks) < 2 or len(other_toks) < 3:
        return None
    all_toks = n02_toks + other_toks
    v02 = h.eval_sys(n02_toks, "D")
    vall = h.eval_sys(all_toks, "D")
    if v02 is None or vall is None or v02 <= 0 or vall <= v02:
        return None
    rt0 = h.extract_line_nums(reverse_lines[0])
    rt1 = h.extract_line_nums(reverse_lines[1])
    if not rt0 or not rt1:
        return None
    if not (h.is_valid_total_line(rt0, "D") and h.is_valid_total_line(rt1, "D")):
        return None
    rv0 = h.eval_sys(rt0, "D")
    rv1 = h.eval_sys(rt1, "D")
    for tot_rt, tot_rv, sub_rv in ((rt0, rv0, rv1), (rt1, rv1, rv0)):
        if (
            tot_rv == vall
            and sub_rv == v02
            and len(tot_rt) >= 2
            and h.has_carry_or_multi(all_toks, tot_rt)
        ):
            val = float(vall)
            return h._result(
                True,
                True,
                "D",
                val,
                val,
                f"N02 dual-channel verified D sum (total={int(vall)}, N02={int(v02)})",
            )
    return None
