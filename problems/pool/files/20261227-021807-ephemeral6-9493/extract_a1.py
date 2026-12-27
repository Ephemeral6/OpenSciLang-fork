"""Parse Eq. (A1) and Tables A1, A3 from the publisher HTML of
Ene et al., Mathematics 2022, 10(21), 4118 (CC BY 4.0) into data_A1.json.
Usage: python -I extract_a1.py PAPER.html data_A1.json
The HTML itself is not shipped; download from https://www.mdpi.com/2227-7390/10/21/4118"""
import sys, re, html, json
s = open(sys.argv[1], encoding='utf-8').read()

def mathml_text(seg):
    seg = re.sub(r'<annotation.*?</annotation>', '', seg, flags=re.S)
    seg = re.sub(r'<msup>\s*<mn>10</mn>\s*<mrow>\s*<mo>[^<]*</mo>\s*<mn>(\d+)</mn>\s*</mrow>\s*</msup>',
                 r' E-\1 ', seg)  # 10^{-6}
    t = html.unescape(re.sub(r'<[^>]+>', ' ', seg))
    return re.sub(r'\s+', ' ', t)

# Eq. (A1): math block just before label (A1)
i = s.find('<label>(A1)</label>')
j = s.rfind('<math', 0, i)
txt = mathml_text(s[j:i])
txt = txt.replace('\u2212', '-').replace('\u00b7', '*')
body = txt.split('=', 1)[1]
pat = re.compile(r'([+-]?)\s*([0-9.]+)\s*(?:\*\s*E-(\d+)\s*)?\*\s*(cos|sin)\s*\(\s*([0-9.]+)\s*\*\s*t\s*\)')
terms = []
pos = 0
for m in pat.finditer(body):
    gap = body[pos:m.start()]
    # line breaks print the sign twice ("- -"); collapse runs of identical signs
    signs = re.sub(r'[^+-]', '', gap) + m.group(1)
    assert signs == '' or len(set(signs)) == 1, (gap, m.group(0))
    sign = -1 if signs.startswith('-') else 1
    c = float(m.group(2)) * (10 ** -int(m.group(3)) if m.group(3) else 1)
    terms.append({'fn': m.group(4), 'coef': sign * c, 'freq': float(m.group(5))})
    pos = m.end()
assert body[pos:].strip() in ('', ','), body[pos:]
cos_t = [t for t in terms if t['fn'] == 'cos']; sin_t = [t for t in terms if t['fn'] == 'sin']

def table_after(label):
    # first <table> whose nearest preceding caption is `label` (e.g. 'Table A1')
    for m in re.finditer(r'<table.*?</table>', s, flags=re.S):
        pre = re.sub(r'<[^>]+>', '', s[max(0, m.start() - 3000):m.start()])
        caps = re.findall(r'Table A\d', pre)
        if caps and caps[-1] == label:
            rows = re.findall(r'<tr.*?</tr>', m.group(0), flags=re.S)
            return [[mathml_text(c).strip() for c in re.findall(r'<t[dh].*?</t[dh]>', r, flags=re.S)] for r in rows]
    raise KeyError(label)

def num(c):
    c = c.replace('\u2212', '-').replace('\u00b7', '*').replace(' ', '')
    m = re.fullmatch(r'(-?[0-9.]+)(?:\*10-(\d+)|\*E-(\d+))?', c)
    e = m.group(2) or m.group(3)
    return float(m.group(1)) * (10 ** -int(e) if e else 1)

def frac(c):
    c = c.replace(' ', '')
    if '/' in c:
        a, b = c.split('/'); return int(a) / int(b)
    return float(c)

A1 = table_after('Table A1')
A3 = table_after('Table A3')
data = {
    'source': 'Ene, Pop, Lapadat, Dungan, Mathematics 2022, 10(21), 4118, Appendix A, Eq. (A1), Tables A1 and A3; CC BY 4.0',
    'cos': cos_t, 'sin': sin_t,
    'tableA1': [{'t': frac(r[0]), 'numerical': num(r[1]), 'oham': num(r[2]), 'eps': num(r[3])} for r in A1[1:]],
    'tableA3_header': A3[0],
    'tableA3': [{'t': frac(r[0]), 'eps': [num(x) for x in r[1:]]} for r in A3[1:]],
}
json.dump(data, open(sys.argv[2], 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
print(len(cos_t), 'cos terms,', len(sin_t), 'sin terms;', len(data['tableA1']), 'A1 rows;', len(data['tableA3']), 'A3 rows')
