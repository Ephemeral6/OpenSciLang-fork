"""Independent recheck of record 20261226-162803-ephemeral6-c665.
Usage: python -I verify.py corpus.json
Tokens as stored in corpus.json; '□' = damaged; unknown signs are '[code]'.
"Previous token" = previous token in the same line; line-initial tokens have no
predecessor (kept in the denominator), damaged predecessors are dropped."""
import json, re, sys, random, statistics
from collections import defaultdict, Counter

d = json.load(open(sys.argv[1], encoding='utf-8'))
A, B = '[yo5h3]', '[tq26t]'
LOC = {'在', '于', '往'}
DAM = '□'

def num(p):
    return int(re.fullmatch(r'H(\d+)', p).group(1)) if re.fullmatch(r'H\d+', p) else None

# ---- Part 1: the two signs
pieces = defaultdict(set); occ = Counter(); occ_hd = Counter(); final_zai = Counter()
final_zai_src = defaultdict(Counter); prev = defaultdict(Counter)
tok_total = tok_hd = 0
for p, ls in d:
    hd = p.startswith('HD')
    for l in ls:
        for i, t in enumerate(l):
            if t != DAM:
                tok_total += 1; tok_hd += hd
            if t in (A, B):
                pieces[t].add(p); occ[t] += 1; occ_hd[t] += hd
                prev[t][l[i-1] if i else '^'] += 1
        if len(l) >= 2 and l[-2] == '在':
            final_zai_src['HD' if hd else 'H'][l[-1]] += 1
for s in (A, B):
    hp = sorted(x for x in pieces[s] if x.startswith('HD'))
    print(s, 'occ', occ[s], 'HD occ', occ_hd[s], 'pieces', len(pieces[s]), 'HD pieces', len(hp))
    print('  pieces', sorted(pieces[s], key=lambda x: (x[:2] == 'HD', int(re.sub(r'\D', '', x)))))
    print('  prev', dict(prev[s]))
    print('  line-final 在X: H', final_zai_src['H'][s], 'HD', final_zai_src['HD'][s])
print('shared pieces', pieces[A] & pieces[B])
print('HD token share (non-damaged tokens)', tok_hd, '/', tok_total, round(tok_hd / tok_total, 4))
print('HD line-final 在X top', final_zai_src['HD'].most_common(5))
print('H  line-final 在X top', final_zai_src['H'].most_common(6))
try:
    from scipy.stats import fisher_exact
    a_hd = sum(x.startswith('HD') for x in pieces[A]); b_hd = sum(x.startswith('HD') for x in pieces[B])
    print('Fisher pieces', [[a_hd, len(pieces[A]) - a_hd], [b_hd, len(pieces[B]) - b_hd]],
          fisher_exact([[a_hd, len(pieces[A]) - a_hd], [b_hd, len(pieces[B]) - b_hd]])[1])
    print('Fisher tokens', fisher_exact([[occ_hd[A], occ[A] - occ_hd[A]], [occ_hd[B], occ[B] - occ_hd[B]]])[1])
except ImportError:
    pass

# ---- Part 2: clustering of Heji piece numbers
hpieces = defaultdict(set); hloc = Counter(); hden = Counter()
seg = []  # (piece number, matched?, counted?) for every non-damaged token in Heji
for p, ls in d:
    n = num(p)
    if n is None:
        continue
    for l in ls:
        for i, t in enumerate(l):
            if t == DAM:
                continue
            hpieces[t].add(n)
            pv = l[i-1] if i else None
            if pv == DAM:
                continue
            m = pv in LOC
            hden[t] += 1; hloc[t] += m
            seg.append((n, m))

def maxwin(ns, w, inclusive):
    ns = sorted(ns); best = (0, None); j = 0
    for i in range(len(ns)):
        while ns[i] - ns[j] > (w if inclusive else w - 1):
            j += 1
        if i - j + 1 > best[0]:
            best = (i - j + 1, ns[j])
    return best

elig = [t for t in hpieces if len(hpieces[t]) >= 5]
print('\nsigns with >=5 Heji pieces', len(elig))
for w in (15, 30, 60):
    for inc in (False, True):
        cl = []
        for t in elig:
            k, start = maxwin(hpieces[t], w, inc)
            if k >= 5 and 2 * k >= len(hpieces[t]):
                cl.append((t, start, hloc[t], hden[t]))
        half = [c for c in cl if c[3] and 2 * c[2] >= c[3]]
        print(f'w={w} {"<=w" if inc else "<w"}: clustered {len(cl)}, ratio>=1/2: {len(half)}',
              [(t, s, f'{a}/{b}') for t, s, a, b in sorted(half, key=lambda c: c[1])])
        if w == 30 and not inc:
            for t in ['芻', '兕', '夢', '麋', '武丁', '[gx21n]', '[5i4ba]', '徹']:
                e = [c for c in cl if c[0] == t]
                print('   ', t, f'{hloc[t]}/{hden[t]}', 'clustered' if e else 'not clustered', e[0][1] if e else '')
for t in [A, '休', '[xyp0n]', '兇', '䖵', '季']:
    print(' prev in Heji', t, {k: v for k, v in Counter(
        (l[i-1] if i else '^') for p, ls in d if num(p) is not None for l in ls
        for i, x in enumerate(l) if x == t).items() if k in LOC})

# ---- Part 3: 400-wide segments
def ratio(lo, hi):
    xs = [m for n, m in seg if lo <= n <= hi]
    return sum(xs), len(xs)
a, b = ratio(7900, 8299); print('\nH7900-8299', a, b, round(a / b, 3))
tot = sum(m for _, m in seg); print('all Heji', tot, len(seg), round(tot / len(seg), 3))
segA = [(n, m) for n, m in seg]
maxn = max(n for n, _ in seg)
rows = []
for lo in range(0, maxn + 1, 400):
    a, b = ratio(lo, lo + 399)
    if b >= 300:
        rows.append((a / b, lo, a, b))
rows.sort(reverse=True)
print('non-overlapping segments with >=300 tokens', len(rows), 'top5', [(lo, f'{a}/{b}', round(r, 3)) for r, lo, a, b in rows[:5]])
rng = random.Random(20261227); rs = []
for _ in range(200):
    lo = rng.randint(1, maxn - 399); a, b = ratio(lo, lo + 399)
    if b >= 300:
        rs.append(a / b)
print('random 200 segments: kept', len(rs), 'median', round(statistics.median(rs), 3), '>=0.161:', sum(r >= 0.161 for r in rs))
# 在/往 only
seg2 = []
for p, ls in d:
    n = num(p)
    if n is None:
        continue
    for l in ls:
        for i, t in enumerate(l):
            if t == DAM or (i and l[i-1] == DAM):
                continue
            seg2.append((n, (l[i-1] if i else None) in {'在', '往'}))
rows2 = []
for lo in range(0, maxn + 1, 400):
    xs = [m for n, m in seg2 if lo <= n <= lo + 399]
    if len(xs) >= 300:
        rows2.append((sum(xs) / len(xs), lo))
rows2.sort(reverse=True)
print('在/往 only top3', [(lo, round(r, 3)) for r, lo in rows2[:3]], 'all', round(sum(m for _, m in seg2) / len(seg2), 3))
