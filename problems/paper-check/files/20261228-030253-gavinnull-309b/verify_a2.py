#!/usr/bin/env python3
"""Independent check of Table A2, Wang et al., Universe 12 (2026) 209 (MDPI HTML page).
Usage: python -I verify_a2.py page.html
Needs lxml. x = printed "Vc (MHz)", y = printed "BW (MHz)", r = printed "BW/Vc".
Readings: A r~y/x, band x+-y/2; B r~x/y, band y+-x/2 (MHz columns swapped); C r~x/y, band x+-y/2.
Ratio test: interval of num/den from half-unit rounding of x, y overlaps r+-0.005. Band 704-4032 MHz."""
import sys, re, statistics, random
from collections import Counter
from decimal import Decimal as D
import lxml.html

doc = lxml.html.parse(sys.argv[1]).getroot()
tab = [t for t in doc.iter('table') if 'A2' in (t.getparent().get('id') or '')][0]
data, group = [], None
for tr in tab.iter('tr'):
    r = [re.sub(r'\s+', ' ', c.text_content()).strip() for c in tr if c.tag in ('td', 'th')]
    if len(r) == 1:
        group = r[0]
    elif len(r) >= 8 and re.match(r'^\d', r[0]):
        data.append((group, r))
dec = lambda s: D(s.replace('−', '-').replace('*', '').strip())
half = lambda s: D(1).scaleb(-len(s.split('.')[1])) / 2 if '.' in s else D('0.5')
isbb = lambda g: 'broad' in g.lower()
LO, HI = D(704), D(4032)

def ratio_ok(n, d, r, tn, td):
    return (n + tn) / (d - td) >= r - D('0.005') and (n - tn) / (d + td) <= r + D('0.005')

def band_ok(c, w):
    return c - w / 2 >= LO and c + w / 2 <= HI

print('groups', dict(Counter(g for g, _ in data)), 'total', len(data))
tot = {k: [0, 0, 0] for k in 'ABC'}
amb, endp = [], {}
for g in dict.fromkeys(g for g, _ in data):
    c = {k: [0, 0, 0] for k in 'ABC'}
    for gg, row in data:
        if gg != g:
            continue
        x, y, r = dec(row[4]), dec(row[5]), dec(row[6])
        tx, ty = half(row[4]), half(row[5])
        t = {'A': (ratio_ok(y, x, r, ty, tx), band_ok(x, y)),
             'B': (ratio_ok(x, y, r, tx, ty), band_ok(y, x)),
             'C': (ratio_ok(x, y, r, tx, ty), band_ok(x, y))}
        for k, (a, b) in t.items():
            for v in (c[k], tot[k]):
                v[0] += a; v[1] += b; v[2] += a and b
        if all(t['A']) and all(t['B']):
            amb.append(row[0])
        e = endp.setdefault(g, [y - x / 2] * 2 + [y + x / 2] * 2)
        e[0], e[1] = min(e[0], y - x / 2), max(e[1], y - x / 2)
        e[2], e[3] = min(e[2], y + x / 2), max(e[3], y + x / 2)
    print(g, {k: '/'.join(map(str, v)) for k, v in c.items()})
print('total', {k: '/'.join(map(str, v)) for k, v in tot.items()})
X = [(g, dec(r[4]), dec(r[5]), dec(r[6])) for g, r in data]
print('header reading: L<704', sum(x - y / 2 < LO for _, x, y, _ in X), ' H>4032', sum(x + y / 2 > HI for _, x, y, _ in X))
print('rows passing both tests under A and B:', amb)
print('Fig.3 relation nu_c > 704 + BW/2: header', sum(x > LO + y / 2 for _, x, y, _ in X), ' reading B', sum(y > LO + x / 2 for _, x, y, _ in X))
for g, e in endp.items():
    print('reading B', g, 'L', e[0], '-', e[1], ' H', e[2], '-', e[3])
for g in endp:
    rr = [r for gg, _, _, r in X if gg == g]
    print('r', g, 'median', statistics.median(rr), 'n(r>=1)', sum(q >= 1 for q in rr), '/', len(rr),
          ' median 1/r', round(statistics.median([1 / q for q in rr]), 3))

def thr(vals):
    v = sorted(set(q for q, _ in vals))
    cands = [v[0] - 1] + [(v[i] + v[i + 1]) / 2 for i in range(len(v) - 1)] + [v[-1] + 1]
    up = [sum((q > t) != b for q, b in vals) for t in cands]
    dn = [sum((q < t) != b for q, b in vals) for t in cands]
    return 'up(all t)=%d dn(all t)=%d up(non-trivial)=%d dn(non-trivial)=%d' % (min(up), min(dn), min(up[1:-1]), min(dn[1:-1]))

for name, f in (('r', lambda x, y, r: r), ('BW=x', lambda x, y, r: x), ('nu_c=y', lambda x, y, r: y),
                ('H=y+x/2', lambda x, y, r: y + x / 2)):
    vals = [(f(x, y, r), isbb(g)) for g, x, y, r in X]
    bv = [q for q, b in vals if b]; av = [q for q, b in vals if not b]
    print(name, 'bb range', min(bv), max(bv), 'median', statistics.median(bv), '| ASC range', min(av), max(av),
          'median', statistics.median(av), '| ASC>=bb_min', sum(q >= min(bv) for q in av),
          'ASC>bb_max', sum(q > max(bv) for q in av), 'ASC in [bb_min,bb_max]', sum(min(bv) <= q <= max(bv) for q in av))
    print('   min misclassified:', thr(vals))
al = [dec(r[7].split('±')[0]) for g, r in data if g == 'MP-ASC']
print('alpha MP-ASC min', min(al), 'max', max(al), 'mean', round(statistics.mean(al), 3), 'sd', round(statistics.stdev(al), 3))
cnt = Counter(r[0].replace('*', '').strip() for _, r in data)
print('IDs listed twice:', [(k, [g for g, r in data if r[0].replace('*', '').strip() == k]) for k, n in cnt.items() if n > 1])
print('Fig.2 control: BW', 2184 - 912, 'nu_c', (2184 + 912) / 2, 'f', round((2184 - 912) / ((2184 + 912) / 2), 4),
      ' B-order (1272,1548,0.82) B:', ratio_ok(D(1272), D(1548), D('0.82'), D(0), D(0)) and band_ok(D(1548), D(1272)),
      ' A:', ratio_ok(D(1548), D(1272), D('0.82'), D(0), D(0)), band_ok(D(1272), D(1548)))
idx = set(random.Random(7).sample(range(len(X)), 10))
fails = [i for i, (g, x, y, r) in enumerate(X)
         if not (ratio_ok(*((y, x) if i in idx else (x, y)), r, D('0.005'), D('0.005')) and band_ok(*((x, y) if i in idx else (y, x))))]
print('injection (seed 7, swap x,y back in 10 rows):', [X[i][0] + ':' + data[i][1][0] for i in sorted(idx)],
      'detected', len(set(fails) & idx), 'false positives', len(set(fails) - idx))

# where are the quoted sentences (DOM order, last numbered heading before each paragraph)
cur, seen = None, set()
for el in doc.iter():
    if el.tag in ('h2', 'h3', 'h4'):
        t = re.sub(r'\s+', ' ', el.text_content()).strip()
        if re.match(r'^\d', t):
            cur = t
    if el.tag == 'div' and 'html-p' in (el.get('class') or ''):
        t = re.sub(r'\s+', ' ', el.text_content())
        for pat in ('substantially larger', 'larger relative bandwidth values', 'span a wide range'):
            if pat in t and pat not in seen:
                seen.add(pat); print('quote "%s" is under heading: %s' % (pat, cur))
