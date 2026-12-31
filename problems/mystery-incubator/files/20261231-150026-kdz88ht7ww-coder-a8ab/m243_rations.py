"""Proto-Elamite M243 barley-product ration reconciliation module.

Encodes the M243 reverse-grain-product 2(N30C) (= 1/15) ration schedule attested on
M263 + M243 tablets (e.g. M263~a at 2(N30C) = 1/15, M260/M264 at 1(N24)+1(N30C) = 2/15
or 1/10, M036/M351 at 1(N30C) = 1/30, M354 at 1(N30D) = 1/60), plus filtering of
same-line worker+ration entries (e.g. 'M036 , 1(N01) 1(N30C)') whose inline C-fraction
is already reconciled by a separate grain line on the reverse.
"""
from fractions import Fraction
from typing import Any

# Explicit scholarly M243 ration schedules: (name, r_M263, r_M260_M264, r_unlisted)
M243_SCHEDULES = (
    ("m243_2n30c_4n30c", Fraction(1, 15), Fraction(2, 15), Fraction(1, 15)),
    ("m243_2n30c_1n24", Fraction(1, 15), Fraction(1, 10), Fraction(1, 15)),
    ("m243_2n30c_1n39b", Fraction(1, 15), Fraction(1, 5), Fraction(1, 15)),
)

INLINE_WORKER_RATES = (
    Fraction(1, 120),
    Fraction(1, 60),
    Fraction(1, 30),
    Fraction(1, 15),
    Fraction(1, 10),
)


def reconcile_m243_double_ration(
    obverse_lines: list[str],
    reverse_lines: list[str],
    reset_idx: int | None,
    h: Any,
) -> dict | None:
    """Reconcile M243-marked reverse totals against intact M263/M260 worker obverses."""
    splits = (
        [
            (obverse_lines + reverse_lines[:reset_idx], reverse_lines[reset_idx:]),
            (obverse_lines, reverse_lines),
        ]
        if reset_idx is not None
        else [(obverse_lines, reverse_lines)]
    )
    for ent_lines, tot_lines in splits:
        if any(
            h.has_true_num_break(ln) and not h.is_broken_header_line(ln, idx)
            for idx, ln in enumerate(ent_lines)
        ):
            continue
        num_ent = [ln for ln in ent_lines if h.extract_line_nums(ln)]
        if len(num_ent) < 3:
            continue
        for ri, rln in enumerate(tot_lines):
            if "M243" not in rln or h.has_unknown_num_break(rln):
                continue
            rtoks = h.extract_line_nums(rln)
            if not rtoks or not h.is_valid_total_line(rtoks, "C"):
                continue
            if not any(s in h.C_FRAC_SIGNS for _, s in rtoks):
                continue
            rv_c = h.eval_sys(rtoks, "C")
            if rv_c is None or rv_c <= 0:
                continue

            # Collect C-values of OTHER intact grain reverse lines (e.g. M297~b , 1(N30C))
            other_rev_c: set[Fraction] = set()
            for rj, rln2 in enumerate(tot_lines):
                if rj != ri and not h.has_unknown_num_break(rln2) and h.has_rev_grain_marker(rln2):
                    rt2 = h.extract_line_nums(rln2)
                    if rt2 and h.is_valid_total_line(rt2, "C"):
                        v2 = h.eval_sys(rt2, "C")
                        if v2 is not None and v2 > 0:
                            other_rev_c.add(v2)

            # Filter out same-line worker+inline-ration lines already accounted on another reverse grain line
            filtered: list[str] = []
            for ln in num_ent:
                tks = h.extract_line_nums(ln)
                cf_tks = [(c, s) for c, s in tks if s in h.C_FRAC_SIGNS]
                int_tks = [(c, s) for c, s in tks if s not in h.C_FRAC_SIGNS]
                if cf_tks and int_tks and other_rev_c and h.has_worker_evidence([ln]):
                    vcf = h.eval_sys(cf_tks, "C")
                    vint = h.eval_sys(int_tks, "D")
                    if vcf is not None and vint is not None and vint > 0 and vcf in other_rev_c:
                        if (vcf / vint) in INLINE_WORKER_RATES:
                            continue
                filtered.append(ln)

            if len(filtered) < 3:
                continue

            for sch_name, r263, r260, r_def in M243_SCHEDULES:
                tot = Fraction(0)
                d_raw = Fraction(0)
                n_263 = 0
                n_unk = 0
                ok = True
                for ln in filtered:
                    tks = h.extract_line_nums(ln)
                    sg = h.extract_before_comma_tokens(ln)
                    last_raw = sg[-1] if sg else ""
                    last_bm = h.base_m(last_raw) if last_raw else ""
                    if any(s in h.C_FRAC_SIGNS for _, s in tks) or h.token_has_grain(last_raw):
                        vc = h.eval_sys(tks, "C")
                        if vc is None:
                            ok = False
                            break
                        tot += vc
                        continue
                    vd = h.eval_sys(tks, "D")
                    if vd is None:
                        vd = h.eval_sys(tks, "B")
                    if vd is None:
                        ok = False
                        break
                    d_raw += vd
                    if last_bm == "M263":
                        tot += vd * r263
                        n_263 += 1
                    elif last_bm in ("M260", "M264", "M262", "M261"):
                        tot += vd * r260
                    elif last_bm in ("M036", "M035", "M351"):
                        tot += vd * Fraction(1, 30)
                    elif last_bm == "M354":
                        tot += vd * Fraction(1, 60)
                    elif n_unk < 1:
                        tot += vd * r_def
                        n_unk += 1
                    else:
                        ok = False
                        break
                if ok and n_263 >= 2 and tot == rv_c and d_raw != rv_c:
                    val = float(rv_c)
                    return h._result(
                        True,
                        True,
                        "D->C",
                        val,
                        val,
                        f"M243 ration schedule ({sch_name})",
                    )
    return None
