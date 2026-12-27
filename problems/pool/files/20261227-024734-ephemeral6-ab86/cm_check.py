"""Independent recheck of the synthetic arithmetic in legacy-826faadb87e1
(conditional-merging interface draft for Park et al., Remote Sens. 2017, 9, 255).

Standard library only, exact Fractions.  Usage: python -B cm_check.py
Does not run or compile Rattle; section C emulates u64 arithmetic in Python.
"""
import sys
from calendar import monthrange
from fractions import Fraction as F

U64 = 2 ** 64
B = 10 ** 6  # 1 mm = 1000 um, B = 1000 mm in um


def hours(y, m):
    return 24 * monthrange(y, m)[1]


def cm(g_ok, s_ok, s, sign=+1):
    """conditional merging at one target: M = G_ok + sign*(S - S_ok)."""
    r = sign * (s - s_ok)
    return r, g_ok + r


def encode(s_um, soft_um, g_um):
    """emulate the two Rattle entries with explicit u64 overflow detection."""
    a = B + s_um
    if a >= U64:
        raise OverflowError("add overflow")
    r = a - soft_um
    if r < 0:
        raise OverflowError("u64 underflow in cm_residual")
    total = g_um + r
    out = 0 if total < B else total - B + 1
    return r, total, out


def run(sign=+1, june_hours=None, clip_mean_wrong=False):
    """returns list of (label, ok) for the record's claimed numbers."""
    res = []
    jh = hours(2013, 6) if june_hours is None else june_hours
    res.append(("B1 hours 2013-05 = 744", hours(2013, 5) == 744))
    res.append(("B1 hours 2013-06 = 720", jh == 720))
    res.append(("B1 0.1 mm/h * 744 h = 74.4 mm", F(1, 10) * hours(2013, 5) == F(744, 10)))
    res.append(("B1 0.1 mm/h * 720 h = 72 mm", F(1, 10) * jh == 72))
    g_ok, s_ok = F(3 + 5, 2), F(8 + 12, 2)
    res.append(("B2 G_ok=4, S_ok=10", (g_ok, s_ok) == (4, 10)))
    claimed = [(12, 2, 6), (10, 0, 4), (8, -2, 2), (6, -4, 0), (5, -5, -1)]
    for s, r_c, raw_c in claimed:
        r, raw = cm(g_ok, s_ok, F(s), sign)
        res.append((f"B2 S={s}: R={r}, raw={raw} (claimed {r_c},{raw_c})", (r, raw) == (r_c, raw_c)))
    # station: S = S_ok at a gauge -> merged equals gauge value regardless of sign
    r, raw = cm(F(3), F(8), F(8), sign)
    res.append(("B2 station keeps gauge value 3", raw == 3))
    # B3 encoding
    for s, r_c, raw_c in claimed:
        r, total, out = encode(1000 * s, 1000 * 10, 1000 * 4)
        want = 0 if raw_c < 0 else 1000 * raw_c + 1
        res.append((f"B3 code S={s}: {out} (claimed {want})", out == want and 0 <= r <= 2 * B))
    worst = max(encode(s, k, g)[1] for s in (0, B) for k in (0, B) for g in (0, B))
    res.append((f"B3 max intermediate {worst} <= 3B", worst <= 3 * B))
    res.append(("B3 raw=0 -> code 1", encode(6000, 10000, 4000)[2] == 1))
    # B4 clipping
    vals = (F(-1), F(9))
    before = sum(vals) / 2
    after = before if clip_mean_wrong else sum(max(F(0), v) for v in vals) / 2
    res.append((f"B4 mean {before} -> {after} (claimed 4 -> 9/2)", (before, after) == (4, F(9, 2))))
    return res


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    main_res = run()
    for lab, ok in main_res:
        print(("ok   " if ok else "FAIL ") + lab)
    print("main checks:", sum(ok for _, ok in main_res), "/", len(main_res))

    # negative controls (error injection): each must produce at least one FAIL
    print("\nnegative controls")
    for name, kw in (("sign flipped R = S_ok - S", dict(sign=-1)),
                     ("June given 744 h", dict(june_hours=744)),
                     ("clip mean not applied", dict(clip_mean_wrong=True))):
        r = run(**kw)
        fails = [lab for lab, ok in r if not ok]
        station = [ok for lab, ok in r if lab.startswith("B2 station")][0]
        print(f" {name}: {len(fails)} FAIL(s) -> {'detected' if fails else 'NOT DETECTED'};"
              f" station check still {'ok' if station else 'fails'}")
    # section C: what the Rattle code itself does outside the stated domain
    print("\nC. u64 emulation outside the caller-side preconditions")
    for s, k, g in ((0, B + 1, 0), (0, 2 ** 32 - 1, 0), (2 ** 32 - 1, 0, 0), (B, 0, 2 ** 32 - 1)):
        try:
            r, total, out = encode(s, k, g)
            print(f" s={s} soft_ok={k} gauge_ok={g}: r={r} (in [0,2B]: {0 <= r <= 2 * B}),"
                  f" out={out}")
        except OverflowError as e:
            print(f" s={s} soft_ok={k} gauge_ok={g}: {e}")


if __name__ == "__main__":
    main()
