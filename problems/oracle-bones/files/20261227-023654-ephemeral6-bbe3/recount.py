"""Independent recount of the 叀……用 frame (verification of gavinnull-fbca).

Usage: python -I -X utf8 recount.py corpus.json [--inject a|b|c] [--selftest]
Written without reading the attachments of the verified record.
"""
import json
import random
import sys
from collections import Counter

ANIMALS = set("牛牢犬廌雞彘羊豚牝豖牡豕馬")
EXTRA = set("宰羖豭鹿兕虎雉鳥魚羌")


def is_unclear(tok):
    return tok == "□" or (tok.startswith("[") and tok.endswith("]"))


def has_animal(mid, aset=ANIMALS):
    return any(ch in aset for tok in mid if not tok.startswith("[") for ch in tok)


def lines(corpus):
    for pid, ls in corpus:
        for ln in ls:
            yield pid, ln


def pairs(corpus, lo=1, hi=4, split_chars=False, stop_at_hui=False):
    """Each 叀 paired with the first following 用 in the same line."""
    out = []
    for pid, ln in lines(corpus):
        toks = ln
        if split_chars:
            toks = []
            for t in ln:
                if t.startswith("["):
                    toks.append(t)
                else:
                    toks.extend(list(t))
        for i, t in enumerate(toks):
            if t != "叀":
                continue
            for j in range(i + 1, len(toks)):
                if stop_at_hui and toks[j] == "叀":
                    break
                if toks[j] == "用":
                    g = j - i - 1
                    if lo <= g <= hi:
                        out.append((pid, tuple(toks[i + 1:j]), tuple(toks)))
                    break
    return out


def summary(ps, aset=ANIMALS):
    n = len(ps)
    an = sum(has_animal(m, aset) for _, m, _ in ps)
    unc = [m for _, m, _ in ps if any(is_unclear(t) for t in m)]
    only_box = sum(1 for m in unc if any(t == "□" for t in m) and not any(t.startswith("[") for t in m))
    only_id = sum(1 for m in unc if any(t.startswith("[") for t in m) and "□" not in m)
    both = len(unc) - only_box - only_id
    unc_noanimal = sum(1 for m in unc if not has_animal(m, aset))
    return dict(total=n, animal=an, unclear=len(unc), only_box=only_box, only_id=only_id,
                both=both, unclear_noanimal=unc_noanimal, no_animal=n - an)


def selftest():
    toy = [
        ["T1", [["叀", "牛", "用"], ["叀", "□", "用"], ["叀", "用"]]],          # g=1 animal; g=1 unclear; g=0 excluded
        ["T2", [["叀", "a", "b", "c", "d", "用"], ["叀", "a", "b", "c", "d", "e", "用"]]],  # g=4 counted; g=5 excluded
        ["T3", [["叀", "[xx]", "羊", "用", "叀", "馬"]]],                      # g=2 animal+unclear; trailing 叀 has no 用
        ["T4", [["叀", "祖乙", "牝", "用"]]],                                  # tokens g=2; chars g=3
    ]
    s = summary(pairs(toy))
    exp = dict(total=5, animal=3, unclear=2, only_box=1, only_id=1, both=0, unclear_noanimal=1, no_animal=2)
    assert s == exp, (s, exp)
    s2 = summary(pairs(toy, split_chars=True))
    assert s2["total"] == 5, s2
    assert len(pairs(toy, lo=0, hi=3)) == 5  # g=0,1,1,2,2 ... check
    print("selftest ok", s)


def control(corpus, ps, seed=1):
    lens = Counter(len(m) for _, m, _ in ps)
    tot = sum(lens.values())
    # (1) all windows in corpus of length L, weighted by length distribution of the frame
    r1 = 0.0
    for L, c in lens.items():
        win = an = 0
        for _, ln in lines(corpus):
            for i in range(len(ln) - L + 1):
                win += 1
                an += has_animal(ln[i:i + L])
        r1 += c / tot * an / win
    # (2) windows ending right before 用, whose preceding token is not 叀; length sampled from distribution
    rng = random.Random(seed)
    Ls = [L for L, c in lens.items() for _ in range(c)]
    w2 = []
    for _, ln in lines(corpus):
        for j, t in enumerate(ln):
            if t != "用":
                continue
            L = rng.choice(Ls)
            i = j - L
            if i < 0:
                continue
            if i >= 1 and ln[i - 1] == "叀":
                continue
            w2.append(ln[i:j])
    # (3) 叀 in a line without 用: next L tokens
    w3 = []
    for _, ln in lines(corpus):
        if "用" in ln:
            continue
        for i, t in enumerate(ln):
            if t == "叀":
                L = rng.choice(Ls)
                if i + 1 + L <= len(ln):
                    w3.append(ln[i + 1:i + 1 + L])
    f = lambda ws: sum(has_animal(w) for w in ws) / len(ws)
    return dict(frame=round(sum(has_animal(m) for _, m, _ in ps) / tot, 3), all_windows=round(r1, 3),
                before_yong=(round(f(w2), 3), len(w2)), after_hui_no_yong=(round(f(w3), 3), len(w3)))


def main():
    args = sys.argv[1:]
    if "--selftest" in args:
        selftest()
        return
    corpus = json.load(open(args[0], encoding="utf-8"))
    if "--inject" in args:
        mode = args[args.index("--inject") + 1]
        if mode == "a":  # remove animal from the two HD459 lines
            for pid, ls in corpus:
                if pid == "HD459":
                    for k, ln in enumerate(ls):
                        ls[k] = [t for t in ln if t not in ("牝", "豕")]
        elif mode == "b":
            corpus.append(["FAKE1", [["叀", "[abcde]", "用"]]])
        elif mode == "c":
            ANIMALS.discard("牛")
    ps = pairs(corpus)
    print("main (token units, gap 1-4):", summary(ps))
    print("stop at intervening 叀:", summary(pairs(corpus, stop_at_hui=True)))
    if "--inject" in args:
        return
    ded = {(p, m) for p, m, _ in ps}
    print("dedup (piece, middle):", len(ded), sum(has_animal(m) for _, m in ded),
          sum(any(is_unclear(t) for t in m) for _, m in ded))
    print("distinct middles:", len({m for _, m, _ in ps}))
    sc = pairs(corpus, split_chars=True)
    print("char split:", summary(sc))
    # which token-unit pairs disappear under char split
    tok_lines = Counter((p, ln) for p, _, ln in ps)
    sc_keys = Counter()
    for p, m, ln in sc:
        sc_keys[(p, "".join(ln))] += 1
    lost = []
    for (p, ln), c in tok_lines.items():
        if sc_keys[(p, "".join(ln))] < c:
            lost.append((p, "".join(ln), c - sc_keys[(p, "".join(ln))]))
    print("lost under char split:", lost)
    print("gap 0-3:", summary(pairs(corpus, lo=0, hi=3)))
    nonbmp = sum(1 for _, m, _ in ps if any(is_unclear(t) or any(ord(ch) > 0xFFFF for ch in t) for t in m))
    print("unclear incl. non-BMP chars:", nonbmp)
    box = sum(t == "□" for _, m, _ in ps for t in m)
    ids = sum(t.startswith("[") for _, m, _ in ps for t in m)
    print("token occurrences: box", box, "id", ids, "sum", box + ids)
    allg = pairs(corpus, lo=1, hi=10 ** 6)
    gc = Counter(len(m) for _, m, _ in allg)
    print("gap distribution:", sorted(gc.items()))
    print("gap>=5:", sum(c for g, c in gc.items() if g >= 5), "5-8:", sum(c for g, c in gc.items() if 5 <= g <= 8),
          ">8:", sum(c for g, c in gc.items() if g > 8), "5-7:", sum(c for g, c in gc.items() if 5 <= g <= 7),
          ">=8:", sum(c for g, c in gc.items() if g >= 8))
    ext = ANIMALS | EXTRA
    newly = [(p, "".join(ln)) for p, m, ln in ps if has_animal(m, ext) and not has_animal(m)]
    print("added by extended animal set:", newly)
    multi = [(p, m) for p, m, _ in ps if any(len(t) > 1 and not t.startswith("[") and set(t) & ANIMALS for t in m)]
    print("animal inside multi-char token:", multi)
    only_niu = sum(1 for _, m, _ in ps if has_animal(m) and not has_animal(m, ANIMALS - {"牛"}))
    print("pairs whose only animal is 牛:", only_niu)
    for pid, want in [("H8162", "□□卜□貞叀牛用"), ("H30695", "叀[vtg60]用大吉"), ("HD198", "壬辰卜[yhwcw]𱀵宜叀[7b9lf]□用")]:
        ok = any("".join(ln) == want for p, ln in lines(corpus) if p == pid)
        print("quote", pid, want, "found" if ok else "NOT FOUND")
    for s in (1, 2, 3):
        print("controls seed", s, control(corpus, ps, seed=s))


if __name__ == "__main__":
    main()


def control_exact(corpus, ps, allow_line_start=False):
    """Deterministic per-length control: every L=1..4 window, per-length animal rate,
    weighted by the frame's gap distribution. Added after reading fbca's control.py
    (definition matched to its comments; code written separately)."""
    lens = Counter(len(m) for _, m, _ in ps)
    tot = sum(lens.values())
    by = {"before": Counter(), "after": Counter()}
    for _, ln in lines(corpus):
        n = len(ln)
        for j, t in enumerate(ln):
            if t == "用":
                for L in range(1, 5):
                    i = j - L
                    if i < 0 or (i == 0 and not allow_line_start):
                        continue
                    if i >= 1 and ln[i - 1] == "叀":
                        continue
                    if "叀" in ln[i:j]:
                        continue
                    by["before"][(L, has_animal(ln[i:j]))] += 1
        for i, t in enumerate(ln):
            if t == "叀" and "用" not in ln[i + 1:]:
                for L in range(1, 5):
                    if i + 1 + L <= n:
                        by["after"][(L, has_animal(ln[i + 1:i + 1 + L]))] += 1
    res = {}
    for k, c in by.items():
        rate = sum(lens[L] / tot * c[(L, True)] / max(1, c[(L, True)] + c[(L, False)]) for L in lens)
        res[k] = (round(rate, 3), sum(c.values()))
    return res


if __name__ == "__main__" and "--exact" in sys.argv:
    _c = json.load(open(sys.argv[1], encoding="utf-8"))
    _ps = pairs(_c)
    print("control_exact:", control_exact(_c, _ps))
    print("control_exact, line-start windows allowed:", control_exact(_c, _ps, allow_line_start=True))
