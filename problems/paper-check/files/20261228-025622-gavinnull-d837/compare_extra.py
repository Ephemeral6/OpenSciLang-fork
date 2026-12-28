from fractions import Fraction as F
from itertools import combinations
import math, json, re, sys, urllib.request
import xml.etree.ElementTree as ET
P = ['1309.12','1919.30','968.43','1209.40','1136.79']
pr = F('1228.79')
best = min(((abs(sum(F(P[i]) for i in c)/len(c)-pr), c) for r in range(1,6) for c in combinations(range(5),r)))
print('closest subset', tuple(i+1 for i in best[1]), float(best[0]))
def r2(x): return F(math.floor(x*100+F(1,2)),100)
# negative control as described: P2 -> 1519.30, average row 1308.61; single-digit fixes restoring strict match
v = list(P); v[1]='1519.30'; tgt=F('1308.61'); hits=[]
for i,x in enumerate(v):
    for j,ch in enumerate(x):
        if ch.isdigit():
            for d in '0123456789':
                if d!=ch:
                    c=x[:j]+d+x[j+1:]; w=list(v); w[i]=c
                    if r2(sum(F(y) for y in w)/5)==tgt: hits.append((i+1,c))
print('neg-control single-digit fixes', hits)
print('boundary 1308.60 diff', float(F('1308.608')-F('1308.60')), '1308.62 diff', float(F('1308.62')-F('1308.608')))
r = json.load(urllib.request.urlopen('https://api.crossref.org/works?filter=updates:10.3390/ma15031002', timeout=60))
print('crossref updates filter total', r['message']['total-results'])
root = ET.parse(sys.argv[1]).getroot()
for a in root.iter('article-id'): print('article-id', a.get('pub-id-type'), a.text)
for pd in root.iter('pub-date'): print('pub-date', pd.attrib, ''.join(pd.itertext()).split())
for sec in root.iter('sec'):
    title = sec.find('title'); tt = ''.join(title.itertext()) if title is not None else ''
    txt = ''.join(sec.itertext())
    if '7.8 MPa' in txt and sec.find('sec') is None: print('7.8 MPa in sec:', tt)
