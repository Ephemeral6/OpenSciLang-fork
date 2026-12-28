"""Independent recount of the "叀 ... 用" figures (oracle-bones, fbca / bbe3).

Usage: python -I -X utf8 hy_check.py corpus.json
Written from fbca's prose definitions only; does not import or copy any other program.
"""
import json
import re
import sys
from collections import Counter

ANIMALS = set("牛牢犬廌雞彘羊豚牝豖牡豕馬")
EXTRA = set("宰羖豭鹿兕虎雉鳥魚羌")
ID = re.compile(r"^\[[0-9a-z]{5}\]$")


def is_id(t):
    return bool(ID.match(t))


def unclear(mid):
    b = any(t == "□" for t in mid)
    i = any(is_id(t) for t in mid)
    return b, i


def animal(mid, chars=ANIMALS):
    return any(any(c in chars for c in t) for t in mid)


def pairs(corpus, split_chars=False, stop_at_hui=False):
    """Yield (piece, line_index, gap, middle_tokens, line_tokens) for each 叀 with a later 用 in its line."""
    for piece, lines in corpus:
        for li, line in enumerate(lines):
            toks = list(line)
            if split_chars:
                s = "".join(toks)
                toks = []
                k = 0
                while k < len(s):  # keep [xxxxx] as one unit, split everything else per code point
                    if s[k] == "[" and ID.match(s[k:k + 7] or ""):
                        toks.append(s[k:k + 7]); k += 7
                    else:
                        toks.append(s[k]); k += 1
            for a, t in enumerate(toks):
                if t != "叀":
                    continue
                for b in range(a + 1, len(toks)):
                    if stop_at_hui and toks[b] == "叀":
                        break
                    if toks[b] == "用":
                        yield piece, li, b - a - 1, toks[a + 1:b], toks
                        break


def summary(sel, chars=ANIMALS):
    n = len(sel)
    an = sum(animal(m, chars) for m in sel)
    ub = ui = both = 0
    for m in sel:
        b, i = unclear(m)
        if b and i:
            both += 1
        elif b:
            ub += 1
        elif i:
            ui += 1
    unc = ub + ui + both
    unc_noan = sum(1 for m in sel if any(unclear(m)) and not animal(m, chars))
    return n, an, unc, (ub, ui, both), unc_noan


def main(path):
    corpus = json.load(open(path, encoding="utf-8"))
    P = list(pairs(corpus))
    sel = [p for p in P if 1 <= p[2] <= 4]
    mids = [p[3] for p in sel]
    n, an, unc, br, una = summary(mids)
    print("A. gap1-4 (corpus tokens): n=%d animal=%d nonanimal=%d unclear=%d (onlybox/onlyid/both=%s) unclear&noanimal=%d"
          % (n, an, n - an, unc, br, una))
    print("   gap distribution of all pairs:", sorted(Counter(p[2] for p in P).items()))
    g5 = [p for p in P if p[2] >= 5]
    print("   gap>=5: %d ; 5-8: %d ; >8: %d ; 5-7: %d ; >=8: %d" % (
        len(g5), sum(5 <= p[2] <= 8 for p in g5), sum(p[2] > 8 for p in g5),
        sum(5 <= p[2] <= 7 for p in g5), sum(p[2] >= 8 for p in g5)))
    # variant: stop if another 叀 intervenes
    selS = [p[3] for p in pairs(corpus, stop_at_hui=True) if 1 <= p[2] <= 4]
    print("   variant stop-at-next-叀:", summary(selS))
    # dedup
    d = {}
    for p in sel:
        d[(p[0], tuple(p[3]))] = p[3]
    dn, dan, dunc, _, _ = summary(list(d.values()))
    print("B. dedup (piece, middle): n=%d animal=%d unclear=%d" % (dn, dan, dunc))
    print("   distinct middles among gap1-4: %d ; among all pairs: %d" % (
        len(set(tuple(m) for m in mids)), len(set(tuple(p[3]) for p in P))))
    # char split
    selC = [p for p in pairs(corpus, split_chars=True) if 1 <= p[2] <= 4]
    print("C. char split gap1-4:", summary([p[3] for p in selC]))
    keyC = Counter((p[0], p[1]) for p in selC)
    keyT = Counter((p[0], p[1]) for p in sel)
    lost = keyT - keyC
    for (pc, li), c in lost.items():
        print("   lost after char split:", pc, "".join(corpus_line(corpus, pc, li)), c)
    # gap 0-3
    sel03 = [p[3] for p in P if 0 <= p[2] <= 3]
    print("D. gap0-3:", summary(sel03))
    # non-BMP as unclear
    nb = sum(1 for m in mids if any(unclear(m)) or any(ord(c) > 0xFFFF for t in m for c in t))
    print("E. unclear incl. non-BMP chars:", nb)
    print("F. occurrences in 139 middles: box=%d id=%d sum=%d" % (
        sum(t == "□" for m in mids for t in m), sum(is_id(t) for m in mids for t in m),
        sum(t == "□" or is_id(t) for m in mids for t in m)))
    # extended animal list
    newp = [p for p in sel if animal(p[3], ANIMALS | EXTRA) and not animal(p[3])]
    print("G. extra animal list adds:", [(p[0], "".join(p[4])) for p in newp])
    multi = [(p[0], t) for p in sel for t in p[3] if len(t) > 1 and not is_id(t)]
    print("   multi-char tokens in middles:", multi, "; with animal char:",
          [x for x in multi if any(c in ANIMALS for c in x[1])])
    # quotes
    for pc, q in [("H8162", "□□卜□貞叀牛用"), ("H30695", "叀[vtg60]用大吉"),
                  ("HD198", "壬辰卜[yhwcw]𱀵宜叀[7b9lf]□用"), ("HD459", "甲寅叀牝一祖乙不用"),
                  ("HD459", "叀艱豕祖甲不用"), ("H30674", "叀茲𮁧用佑正"), ("HD475", "乙巳卜叀璧用"),
                  ("H460", "叀羌用")]:
        lines = ["".join(l) for pid, ls in corpus if pid == pc for l in ls]
        print("Q.", pc, q, "exact-line" if q in lines else ("substring" if any(q in l for l in lines) else "MISSING"))
    # controls
    Ldist = Counter(len(m) for m in mids)
    print("H. length distribution of 139:", sorted(Ldist.items()), " ratio=%.3f" % (an / n))
    controls(corpus, Ldist, n)


def corpus_line(corpus, pc, li):
    for pid, ls in corpus:
        if pid == pc:
            return ls[li]
    return []


def weighted(windows_by_L, Ldist, n):
    tot = 0.0
    for L, c in Ldist.items():
        w = windows_by_L.get(L, [])
        r = sum(animal(x) for x in w) / len(w) if w else 0.0
        tot += r * c / n
    return tot


def controls(corpus, Ldist, n):
    allw = {L: [] for L in range(1, 5)}
    for _, ls in corpus:
        for l in ls:
            for L in range(1, 5):
                for a in range(0, len(l) - L + 1):
                    allw[L].append(l[a:a + L])
    print("I. all windows weighted: %.4f  (counts %s)" % (weighted(allw, Ldist, n), {L: len(v) for L, v in allw.items()}))
    # before 用: several readings of "前面不是叀"
    for name, cond in [
        ("tok-before-window!=叀", lambda l, a, u: a == 0 or l[a - 1] != "叀"),
        ("no 叀 in window or before", lambda l, a, u: "叀" not in l[max(0, a - 1):u]),
        ("no 叀 anywhere before 用", lambda l, a, u: "叀" not in l[:u]),
    ]:
        w = {L: [] for L in range(1, 5)}
        npos = 0
        for _, ls in corpus:
            for l in ls:
                for u, t in enumerate(l):
                    if t != "用":
                        continue
                    hit = False
                    for L in range(1, 5):
                        a = u - L
                        if a < 0 or not cond(l, a, u):
                            continue
                        w[L].append(l[a:u]); hit = True
                    npos += hit
        print("J. before-用 [%s]: weighted=%.4f segs=%d positions=%d" % (
            name, weighted(w, Ldist, n), sum(len(v) for v in w.values()), npos))
    w = {L: [] for L in range(1, 5)}
    npos = 0
    for _, ls in corpus:
        for l in ls:
            if "用" in l:
                continue
            for a, t in enumerate(l):
                if t != "叀":
                    continue
                npos += 1
                for L in range(1, 5):
                    if a + 1 + L <= len(l):
                        w[L].append(l[a + 1:a + 1 + L])
    print("K. after 叀 in lines without 用: weighted=%.4f segs=%d 叀-positions=%d" % (
        weighted(w, Ldist, n), sum(len(v) for v in w.values()), npos))


def selftest():
    c = [["T1", [["叀", "牛", "用"], ["叀", "□", "[abcde]", "用"], ["叀", "a", "b", "c", "d", "e", "用"],
                 ["叀", "用"], ["叀", "羊", "叀", "x", "用"], ["叀", "祖乙", "y"]]]]
    P = list(pairs(c))
    got = [(p[2], "".join(p[3])) for p in P]
    exp = [(1, "牛"), (2, "□[abcde]"), (5, "abcde"), (0, ""), (3, "羊叀x"), (1, "x")]
    assert got == exp, got
    s = summary([p[3] for p in P if 1 <= p[2] <= 4])
    assert s == (4, 2, 1, (0, 0, 1), 1), s
    assert len([p for p in pairs(c, stop_at_hui=True) if 1 <= p[2] <= 4]) == 3
    print("selftest ok")


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    else:
        main(sys.argv[1])
