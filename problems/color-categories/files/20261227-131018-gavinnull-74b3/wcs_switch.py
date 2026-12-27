"""Independent check of person-level name switching between adjacent WCS chips.

Usage: python -I wcs_switch.py DIR_WITH_WCS_TXT_FILES
Reads chip.txt, dict.txt, term.txt from the World Color Survey archive
(WCS-Data-20110316.zip). Prints only aggregate numbers.
"""
import sys, os, collections, itertools

d = sys.argv[1]
PLACEHOLDER = {'??', '?', '*', 'unknown', ''}

chip = {}  # chip number -> (row letter, hue column)
pos = {}
for line in open(os.path.join(d, 'chip.txt'), encoding='latin-1'):
    f = line.rstrip('\n').split('\t')
    if not f[0].isdigit():
        continue
    chip[int(f[0])] = (f[1], int(f[2]))
    pos[(f[1], int(f[2]))] = int(f[0])

dic = collections.defaultdict(lambda: collections.defaultdict(set))
for line in open(os.path.join(d, 'dict.txt'), encoding='utf-8'):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    dic[int(f[0])][f[3].strip()].add(f[2].strip())


def valid_code(l, code):
    t = dic[l].get(code)
    if not t or len(t) != 1:
        return False
    return next(iter(t)).lower() not in PLACEHOLDER


ans = collections.defaultdict(dict)  # lang -> {(speaker, chip): code}
raw = collections.defaultdict(lambda: collections.defaultdict(list))
for line in open(os.path.join(d, 'term.txt'), encoding='latin-1'):
    f = line.rstrip('\n').split('\t')
    l, s, c = int(f[0]), int(f[1]), int(f[2])
    raw[l][(s, c)].append(f[3].strip() if len(f) > 3 else '')
for l, cells in raw.items():
    for k, v in cells.items():
        if len(v) == 1 and valid_code(l, v[0]):
            ans[l][k] = v[0]


def pair_stats(l, c1, c2):
    spk = sorted({s for (s, c) in ans[l] if c in (c1, c2)})
    pairs = [(ans[l][(s, c1)], ans[l][(s, c2)]) for s in spk
             if (s, c1) in ans[l] and (s, c2) in ans[l]]
    return pairs


def bounds(pairs):
    n = len(pairs)
    a = collections.Counter(x for x, _ in pairs)
    b = collections.Counter(y for _, y in pairs)
    terms = set(a) | set(b)
    D = sum(abs(a[t] - b[t]) for t in terms) / (2 * n)
    lo = round(n * D)
    hi = n - max([0] + [a[t] + b[t] - n for t in terms])
    k = sum(1 for x, y in pairs if x != y)
    return n, a, b, D, lo, hi, k


# 1. Worked example: Cavinena (language 21), chips E4 and E5
c1, c2 = pos[('E', 4)], pos[('E', 5)]
pairs = pair_stats(21, c1, c2)
n, a, b, D, lo, hi, k = bounds(pairs)
print('Cavinena E4 chip', c1, 'E5 chip', c2, 'n', n)
print(' E4 counts', dict(a), ' E5 counts', dict(b), ' D', D)
print(' switchers', k, ' bounds from marginals', lo, hi)
print(' transitions', dict(collections.Counter((x, y) for x, y in pairs if x != y)))

# 2. Brute-force check of the bound formulas on small cases
def brute(n, K):
    bad = gaps = 0
    for x in itertools.product(range(K), repeat=n):
        a = collections.Counter(x)
        perms = set(itertools.permutations(x))  # all second-chip assignments with given multiset
        for ycnt in itertools.combinations_with_replacement(range(K), n):
            b = collections.Counter(ycnt)
            ks = set()
            for y in set(itertools.permutations(ycnt)):
                ks.add(sum(1 for i in range(n) if x[i] != y[i]))
            D = sum(abs(a[t] - b[t]) for t in range(K)) / (2 * n)
            lo = round(n * D)
            hi = n - max([0] + [a[t] + b[t] - n for t in range(K)])
            if min(ks) != lo or max(ks) != hi:
                bad += 1
            if ks != set(range(lo, hi + 1)):
                gaps += 1
    return bad, gaps
for n_, K_ in [(2, 2), (3, 3), (4, 3), (5, 3), (4, 4), (6, 3)]:
    print('brute n=%d K=%d (min/max mismatches, cases with unattainable intermediate counts):' % (n_, K_), brute(n_, K_))

# 3. Aggregate over languages: rows B..I, 40 adjacent hue pairs incl. 40-1
rows = 'BCDEFGHI'
MIN_N, MIN_PAIRS = 10, 300
lang_ok = []
resp = set()
ncombo = 0
nperson = 0
sums = collections.defaultdict(list)
for l in sorted(raw):
    rec = []
    for r in rows:
        for h in range(1, 41):
            h2 = h % 40 + 1
            p = pair_stats(l, pos[(r, h)], pos[(r, h2)])
            if len(p) >= MIN_N:
                n, a, b, D, lo, hi, k = bounds(p)
                rec.append((n, D, lo / n, hi / n, k / n, r, h, l, p))
    if len(rec) >= MIN_PAIRS:
        lang_ok.append(l)
        ncombo += len(rec)
        nperson += sum(x[0] for x in rec)
        for x in rec:
            for s in {s for (s, c) in ans[l] if c in (pos[(x[5], x[6])], pos[(x[5], x[6] % 40 + 1)])}:
                if (s, pos[(x[5], x[6])]) in ans[l] and (s, pos[(x[5], x[6] % 40 + 1)]) in ans[l]:
                    resp.add((l, s))
        m = lambda i: sum(x[i] for x in rec) / len(rec)
        sums['D'].append(m(1)); sums['lo'].append(m(2)); sums['hi'].append(m(3)); sums['k'].append(m(4))
        sums['gap'].append(m(4) - m(2))
print('languages total', len(raw), 'qualifying', len(lang_ok))
print('respondents', len(resp), 'combos', ncombo, 'person-pairs', nperson)
for key in ['D', 'lo', 'hi', 'k', 'gap']:
    v = sums[key]
    print('lang-equal mean of pair-equal mean', key, round(sum(v) / len(v), 4))
# Cases with D == 0 but switchers > 0
