"""Independent re-implementation: NAME-frame rank under various two-character unit rules.
Usage: python -I -X utf8 myunits.py corpus.json [--reps N] [--inject]
Stdlib only.
"""
import json, sys, random, collections

FRAMECH = set('令乎比叀叶以率弗其翦于在自')
STOP = FRAMECH | {'□', '貞', '卜'}
TARGETS = ['[2lep3]', '般', '乘', '沚', '雀', '畢', '戉', '臣', '望', '師']
WATCH = [('占', '曰'), ('用', '不'), ('雀', '伐'), ('牧', '用'), ('帚', '往'), ('畢', '今'), ('視', '戎'),
         ('師', '般'), ('望', '乘'), ('多', '臣'), ('沚', '𪭑'), ('沚', '戓'), ('伐', '𢀛')]
# labels copied from the record's criteria.md, used only to compare counts
XLAB = '占曰 用不 牧用 帚往 畢今 畢先 雀伐 視戎 御羌 伐𢀛 一封'.split()
NLAB = '師般 望乘 沚戓 沚𪭑 帚好 帚妌 射臿 犬延 侯告 伯戓 危方 多尹 多臣 多馬 亞[gs24s]'.split()


def left_ok(t, i, ext):
    """frame from left side of span starting at i"""
    p = t[i - 1] if i >= 1 else None
    if p in ('令', '乎'):
        return True
    if ext and p == '比':
        return True
    return False


def right_ok(t, j, ext):
    """frame from right side of span ending at j (inclusive)"""
    n1 = t[j + 1] if j + 1 < len(t) else None
    n2 = t[j + 2] if j + 2 < len(t) else None
    if n1 in ('叶', '以', '率'):
        return True
    if (n1, n2) in (('弗', '其'), ('弗', '翦'), ('其', '翦')):
        return True
    if ext and (n1, n2) in (('亡', '害'), ('不', '昷')):
        return True
    return False


def hui_ok(t, i, j):
    return i >= 1 and t[i - 1] == '叀' and j + 1 < len(t) and t[j + 1] == '令'


def span_frame(t, i, j, ext):
    return left_ok(t, i, ext) or right_ok(t, j, ext) or hui_ok(t, i, j)


def load(path):
    return json.load(open(path, encoding='utf-8'))


def piece_sets(corpus):
    ps = collections.defaultdict(set)
    for pid, ins in corpus:
        for t in ins:
            for x in t:
                ps[x].add(pid)
    return ps


def pair_stats(corpus, ext):
    """for each adjacent pair (a,b) with both not in STOP: pieces adjacent, pieces in frame, pieces outside frame"""
    adj = collections.defaultdict(set)
    infr = collections.defaultdict(set)
    outfr = collections.defaultdict(set)
    for pid, ins in corpus:
        for t in ins:
            for i in range(len(t) - 1):
                a, b = t[i], t[i + 1]
                if a in STOP or b in STOP:
                    continue
                adj[(a, b)].add(pid)
                if span_frame(t, i, i + 1, ext):
                    infr[(a, b)].add(pid)
                else:
                    outfr[(a, b)].add(pid)
    return adj, infr, outfr


def select_units(corpus, ps, ext, rule, param=None):
    adj, infr, outfr = pair_stats(corpus, ext)
    r0 = {p for p, s in infr.items() if len(s) >= 2}
    if rule == 'R0':
        return r0
    if rule == 'R1':
        th = param
        out = set()
        for p in r0:
            na = len(adj[p])
            if na < 3:
                continue
            coh = max(na / len(ps[p[0]]), na / len(ps[p[1]]))
            if coh >= th:
                out.add(p)
        return out
    if rule == 'R2':
        return {p for p in r0 if len(outfr.get(p, ())) >= param}
    if rule == 'R3':
        rank = sorted((x for x in ps if x != '□'), key=lambda x: -len(ps[x]))
        top = set(rank[:param])
        return {p for p in r0 if p[0] not in top and p[1] not in top}
    if rule == 'R4':
        a = select_units(corpus, ps, ext, 'R1', 0.2)
        b = select_units(corpus, ps, ext, 'R2', 1)
        return a & b
    raise ValueError(rule)


def name_pieces(corpus, units, ext, blank_target=None):
    """return dict char -> set of pieces where some occurrence is in NAME frame"""
    hit = collections.defaultdict(set)
    for pid, ins in corpus:
        for t in ins:
            L = len(t)
            for i, x in enumerate(t):
                ok = span_frame(t, i, i, ext)
                if not ok and units:
                    if i + 1 < L and (x, t[i + 1]) in units and span_frame(t, i, i + 1, ext):
                        ok = True
                    elif i >= 1 and (t[i - 1], x) in units and span_frame(t, i - 1, i, ext):
                        ok = True
                if ok:
                    hit[x].add(pid)
    return hit


def ranks(ps, hit, minp=20):
    chars = [x for x in ps if x != '□' and len(ps[x]) >= minp]
    ratio = {x: len(hit.get(x, ())) / len(ps[x]) for x in chars}
    vals = sorted(ratio.values(), reverse=True)
    rk = {x: 1 + sum(1 for v in vals if v > ratio[x]) for x in chars}
    return chars, ratio, rk


def pseudo(corpus, units, ext, reps, seed, npieces=66):
    rng = random.Random(seed)
    # positions of non-blank tokens per piece
    pos = []
    for k, (pid, ins) in enumerate(corpus):
        pp = [(m, i) for m, t in enumerate(ins) for i, x in enumerate(t) if x != '□']
        if pp:
            pos.append((k, pp))
    res = []
    for _ in range(reps):
        sample = rng.sample(pos, npieces)
        h = 0
        for k, pp in sample:
            m, i = rng.choice(pp)
            t = corpus[k][1][m]
            ok = span_frame(t, i, i, ext)
            x = t[i]
            if not ok and units:
                if i + 1 < len(t) and (x, t[i + 1]) in units and span_frame(t, i, i + 1, ext):
                    ok = True
                elif i >= 1 and (t[i - 1], x) in units and span_frame(t, i - 1, i, ext):
                    ok = True
            h += ok
        res.append(h / npieces)
    res.sort()
    return sum(res) / reps, res[int(0.975 * reps) - 1], res[-1]


def inject(corpus):
    """control design taken from fc8e (its method step 3); the fake corpus is my own implementation.
    positive control: [zz1][zz2] always adjacent, 3 pieces after 令, 3 outside frames.
    negative control: [zz3][zz4] only in 2 pieces as 令[zz3][zz4]; each also adjacent to others in 30 pieces."""
    c = [list(x) for x in corpus]
    extra = []
    for k in range(3):
        extra.append(['P%d' % k, [['貞', '令', '[zz1]', '[zz2]', '伐', '方']]])
    for k in range(3, 6):
        extra.append(['P%d' % k, [['貞', '[zz1]', '[zz2]', '受', '年']]])
    for k in range(2):
        extra.append(['N%d' % k, [['貞', '令', '[zz3]', '[zz4]', '伐']]])
    for k in range(30):
        extra.append(['NA%d' % k, [['貞', '[zz3]', '受', '年']]])
        extra.append(['NB%d' % k, [['貞', '王', '[zz4]', '亡', '尤']]])
    return c + extra


def main():
    path = sys.argv[1]
    reps = 1000
    seed = 1
    if '--reps' in sys.argv:
        reps = int(sys.argv[sys.argv.index('--reps') + 1])
    corpus = load(path)
    if '--inject' in sys.argv:
        corpus = inject(corpus)
    ps = piece_sets(corpus)
    print('pieces', len(corpus), 'chars>=20 pieces', sum(1 for x in ps if x != '□' and len(ps[x]) >= 20),
          'chars>20', sum(1 for x in ps if x != '□' and len(ps[x]) > 20))
    configs = [('A', False, None, None), ('E-NONE', True, None, None), ('E-R0', True, 'R0', None)]
    for th in (0.1, 0.2, 0.3):
        configs.append(('E-R1-%.1f' % th, True, 'R1', th))
    for m in (1, 2):
        configs.append(('E-R2-m%d' % m, True, 'R2', m))
    for K in (30, 60):
        configs.append(('E-R3-K%d' % K, True, 'R3', K))
    configs.append(('E-R4', True, 'R4', None))
    for name, ext, rule, param in configs:
        units = select_units(corpus, ps, ext, rule, param) if rule else set()
        hit = name_pieces(corpus, units, ext)
        chars, ratio, rk = ranks(ps, hit)
        top = sorted(chars, key=lambda x: -ratio[x])[:8]
        print('==', name, 'units', len(units))
        print('  targets:', ' '.join('%s %d/%d r%d' % (x, len(hit.get(x, ())), len(ps[x]), rk[x]) for x in TARGETS if x in rk))
        print('  top8:', ' '.join('%s %.3f' % (x, ratio[x]) for x in top))
        print(('  watch kept: ' + ' '.join(a + b for a, b in WATCH if (a, b) in units)).rstrip())
        print(('  watch dropped: ' + ' '.join(a + b for a, b in WATCH if (a, b) not in units)).rstrip())
        if '--inject' in sys.argv:
            print('  ctrl zz1zz2 kept', ('[zz1]', '[zz2]') in units, 'zz3zz4 kept', ('[zz3]', '[zz4]') in units)
        if reps and '--inject' not in sys.argv:
            mean, q, mx = pseudo(corpus, units, ext, reps, seed)
            print('  pseudo mean %.3f q97.5 %.3f max %.3f' % (mean, q, mx))
        us = {a + b for a, b in units}
        print('  X kept %d/11, N kept %d/15' % (len(us & set(XLAB)), len(us & set(NLAB))))
        if True:
            print(('  units list: ' + ' '.join(a + b for a, b in sorted(units))).rstrip())


main()
