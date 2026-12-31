"""python site.py season-summary-2001.pdf  (PyMuPDF 1.25.3)
Source https://monarchwatch.org/download/pdf/season-summary-2001.pdf
"""
import re,sys,hashlib,fitz
from pathlib import Path
from collections import Counter,defaultdict
from datetime import datetime
from itertools import product,combinations
pdf=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(pdf).hexdigest()=="0153a883e4a8b6c8b99a084a80b63bcd166f34086d6ea8079333cf42131bce1c"
book=fitz.open(stream=pdf,filetype='pdf')
raw=[]; pages={}
for p in range(19,50):
    by_y=defaultdict(list)
    for x,y,x1,_,w,*rest in book[p-1].get_text("words"):
        by_y[round(y,1)].append((x,x1,w))
    for a in by_y.values():
        words=sorted(a)
        code=words[0][2]
        if not (words[0][0]<65 and re.fullmatch('[A-Z0-9]{5,6}',code) and re.search('[0-9]',code)): continue
        pages[code]=p; values=[]
        for centre in [62,136,231.5,284,317.7,381,492,570]:
            end=min(range(len(words)),key=lambda i:abs((words[0][0]+words[i][1])/2-centre))
            values.append(' '.join(w for x,x1,w in words[:end+1]))
            words=words[end+1:]
        assert not words
        raw.append(dict(zip("code tagger place date reportDate site reporter miles".split(),values)))
assert len(raw)==1962
codes=Counter(x['code'] for x in raw)
def eligible(x):
    if codes[x['code']]!=1 or '?' in x['place']:return False
    if x['site'] not in ('El Rosario, MICH, MX','Sierra Chincua, MICH, MX'):return False
    try:return datetime.strptime(x['date'],'%m-%d-%y').year==2001
    except ValueError:return False
rows=[x for x in raw if eligible(x)]
print('eligible',len(rows))
rows=[x for x in rows if not re.fullmatch('Lawrence,+ KS',x['place']) and 'murphy' not in x['tagger'].lower()]
for x in rows:
    x['prefix']=x['code'][:3]
    x['archive']=x['site'].split(',')[0] # short site label, PDF only
full=[x for x in rows if re.fullmatch('[A-Z]{3}[0-9]{3}',x['code'])]
strict=[x for x in full if not x['place'].endswith('IA') and x['place']!='Cannon Falls, MN']
def analysis(rs,fields,cond=lambda a,b:True):
    groups=defaultdict(list)
    for x in rs:
        groups[tuple(x[k] for k in fields)].append(x)
    pairs=[]; matching=[]; split=[]
    reps=[g for g in groups.values() if len(g)>1]
    for g in reps:
        l=[x for x in g if x['archive']=='El Rosario']
        r=[x for x in g if x['archive']=='Sierra Chincua']
        edges=[(a,b) for a,b in product(l,r) if cond(a,b)]
        if not edges: continue
        pairs+=edges
        split.append(g)
        taken={}
        def assign(a,seen):
            for i,b in enumerate(r):
                if i in seen or not cond(a,b):continue
                seen.add(i)
                if i not in taken or assign(taken[i],seen):
                    taken[i]=a
                    return True
            return False
        for a in l:assign(a,set())
        matching.extend((a,r[i]) for i,a in taken.items())
    print(len(rs),len(reps),sum(map(len,reps)),len(split),len(pairs),len(matching),len(set(a['place'] for a,b in matching)),len(set(a['tagger'] for a,b in matching)),len(set(x['reporter'] for pair in matching for x in pair)))
    return matching
print('N repeated_groups repeated_N split_groups cross_pairs disjoint_pairs towns taggers reporters')
keys=['place','date','tagger','prefix']
def different(a,b):return a['reporter']!=b['reporter']
def dated(a,b):
    try:
        da,db=[datetime.strptime(x['reportDate'],'%m-%d-%y') for x in (a,b)]
    except ValueError:return False
    return different(a,b) and da!=db
def adjacent(a,b):return abs(int(a['code'][3:])-int(b['code'][3:]))==1
print('omit Lawrence and Murphy, town-day then town-day-tagger')
analysis(rows,keys[:2])
analysis(rows,keys[:3])
for rs in [full,strict]:
    print('prefix total; same reporter; different reporter; different reporter and report date; adjacent; adjacent different reporter and report date')
    analysis(rs,keys)
    analysis(rs,keys+['reporter'])
    analysis(rs,keys,different)
    analysis(rs,keys,dated)
    analysis(rs,keys,adjacent)
    analysis(rs,keys,lambda a,b:adjacent(a,b) and dated(a,b))

pairs=[(a,b) for a,b in combinations(strict,2)
       if all(a[k]==b[k] for k in keys) and adjacent(a,b)]
split=[(a,b) for a,b in pairs if a['site']!=b['site']]
print('strict adjacent total, split, split with distinct reporter and known unequal report dates',
      len(pairs),len(split),sum(dated(a,b) for a,b in split))
for pair in split:
    print(' '.join('p%d %s'%(pages[x['code']],x['code']) for x in pair))

from blocks import audit_blocks
audit_blocks(strict)
