"""Python 3.9+ standard library. Run python -B verify.py in a fresh folder.
Writes matrix.csv, results.csv, pairs.csv, events.csv and support.csv beside this file.
Analysis by kdz88ht7ww-coder with GPT-6 (Codex). CC BY 4.0.
Data adapted from James D. Darling et al. (2019), Scientific Reports 9, 7002,
https://doi.org/10.1038/s41598-019-42233-7 Tables 1 and 3, CC BY 4.0
https://creativecommons.org/licenses/by/4.0/ . Dates standardized and detections
binarized. PJHM = Philippines, Japan, Hawaii, Mexico. a F b c = 4a 4aF 4b 4c.
E and W always name the direction FROM prior site TO destination.
"""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from collections import Counter
import csv

out = Path(__file__).resolve().parent
sites = "PJHM"
years = range(2011, 2014)
# Table 3 p6, each group is 2011-13, site order P J H M. x and X both count.
rows = {
'1': '111 111 100 000',
'2': '111 111 000 000',
'3': '111 111 111 011',
'a': '111 111 111 111',
'F': '001 010 111 111',
'b': '000 000 100 100',
'c': '001 011 011 011',
'5': '000 000 011 011',
'6': '111 111 111 011',
'7': '000 000 010 110',
'8': '000 000 010 110'}
# Table 1 p3 in year-major order. MM-DD inclusive endpoints, December precedes January.
effort = [
(8200,4,'04-03','04-18'),(11130,4,'04-17','04-30'),(13995,9,'01-23','04-10'),(5530,8,'01-08','03-13'),
(26395,13,'03-06','04-16'),(16095,7,'03-07','04-21'),(22685,18,'12-14','04-07'),(14305,8,'02-08','03-16'),
(10740,2,'03-12','03-13'),(20325,11,'01-30','04-21'),(17170,16,'01-07','04-11'),(7885,13,'01-15','03-19')]
assert [r.count('1') for r in rows.values()] == [7,6,11,12,8,2,7,4,11,3,3]
assert [sum('1' in s for s in r.split()) for r in rows.values()] == [3,2,4,4,4,2,4,2,4,2,2]
raw = {(s,y):{k for k,r in rows.items() if r.split()[i][j]=='1'}
       for i,s in enumerate(sites) for j,y in enumerate(years)}
assert list(map(len,raw.values())) == [5,5,7,5,7,6,6,8,6,5,8,6]

def partitions(x):
    if not x:
        yield ()
        return
    for p in partitions(x[:-1]):
        yield p+(x[-1],)
        for i in range(len(p)):
            yield p[:i]+(p[i]+x[-1],)+p[i+1:]

def save(name, header, data):
    with (out/name).open('w',newline='',encoding='utf8') as f:
        w=csv.writer(f)
        w.writerow(header.split())
        w.writerows(data)

def labels(a):
    return ' '.join(sorted(a))

def support(key,x):
    risk,gains,timing,success=Counter(),Counter(),Counter(),Counter()
    for y in (2011,2012):
        for k in sorted(set.union(*x.values())):
            old={s for s in sites if k in x[s,y]}
            new={s for s in sites if k in x[s,y+1]}
            occupied=''.join(s for s in sites if s in old)
            assert sites.startswith(occupied) or sites.endswith(occupied)
            sides=set()
            kinds=set()
            for d in set(sites)-old:
                directions={'E' if sites.index(s)<sites.index(d) else 'W' for s in old}
                assert len(directions)<=1
                side=next(iter(directions),'-')
                sides.add(side)
                risk[side]+=1
                gains[side]+=int(d in new)
                if d in new:
                    assert new-{d}
                    assert not old or old & new
                for s in set(sites)-{d}:
                    t=int(s in old)+2*int(s in new)
                    kinds.add(t)
                    timing[t]+=1
                    success[t]+=int(d in new)
            assert len(sides)<=1
            if key=='a|F|b|c':
                assert not {1,2}<=kinds
    assert sum(timing.values())==3*sum(risk.values())
    assert gains['E']==2<=gains['W']<=6
    return [key]+[v for s in 'EW-' for v in (gains[s],risk[s])]+[
        v for t in (1,2,3,0) for v in (success[t],timing[t])]

def main():
    supports=[]
    assert (sum(e[0] for e in effort),sum(e[1] for e in effort))==(174455,113)
    n={(s,y):effort[4*j+i][1] for j,y in enumerate(years) for i,s in enumerate(sites)}
    save('matrix.csv','site year seconds singers start end labels',
         [(s,y,*effort[4*j+i],labels(raw[s,y])) for j,y in enumerate(years) for i,s in enumerate(sites)])
    print('seconds, singer counts:',sum(e[0] for e in effort),sum(e[1] for e in effort))
    summary,details,events=[],[],[]
    for p in partitions('aFbc'):
        key='|'.join(p)
        m={k:block for block in p for k in block}
        x={sy:{m.get(k,k) for k in v} for sy,v in raw.items()}
        supports.append(support(key,x))
        hits=Counter()
        delta=[]
        retained=[]
        for y in (2011,2012):
            for l,r in combinations(sites,2):
                vals=[]
                record=[key,y,l+r]
                for s,d,direction in ((l,r,'E'),(r,l,'W')):
                    matched=x[s,y] & (x[d,y+1]-x[d,y])
                    den=len(x[s,y] | x[d,y+1])
                    vals.append(Q(len(matched),den))
                    hits.update((y,d,k,direction) for k in matched)
                    record.extend([labels(matched),den,vals[-1]])
                delta.append(vals[0]-vals[1])
                if min(n[z,t] for z in (l,r) for t in (y,y+1))>=4:
                    retained.append(delta[-1])
                details.append(record+[delta[-1]])
        counts=Counter()
        for y in (2011,2012):
            for d in sites:
                for k in sorted(x[d,y+1]-x[d,y]):
                    e,w=(hits[y,d,k,t] for t in 'EW')
                    events.append([key,y,d,k,e,w])
                    counts.update(dict(total=1,E=e,W=w,uE=int(e>0),uW=int(w>0),
                                       both=int(e*w>0),none=int(e+w==0)))
        assert counts['total']==counts['uE']+counts['uW']-counts['both']+counts['none']
        row=[key,sum(delta)/12,sum(delta[:6])/6,sum(delta[6:])/6]+[counts[k] for k in 'E W uE uW both none total'.split()]
        assert len(retained)==9
        row.append(sum(retained)/len(retained))
        assert counts['both']==0 and counts['E']==6
        assert {(y,d,k):v for (y,d,k,t),v in hits.items() if t=='E'}=={
            (2011,'M','3'):3,(2011,'M','6'):3}
        assert all(hits[2011,'H',k,'W']==1 for k in '78')
        assert supports[-1][1:7:2]==[counts['uE'],counts['uW'],counts['none']]
        summary.append(row)
        print(*row)
    assert len(set(r[0] for r in summary))==15 and len(details)==180
    assert {r[0] for r in summary if r[1]>0}=={'aF|b|c','aFc|b','aFb|c','aFbc'}
    assert all(r[1] for r in summary)
    by={r[0]:r for r in summary}
    assert by['a|F|b|c'][1:]==[Q(-1343,30240),Q(11,432),Q(-4,35),6,10,2,5,0,5,12,Q(11,648)]
    assert by['aF|b|c'][1]==Q(3*Q(2,9)-Q(2,8)-Q(1,6)-2*Q(1,9),12)==Q(1,432)
    assert by['aFbc'][1]==(2*Q(2,8)+Q(2,7)-Q(2,6))/12==Q(19,504)
    assert supports[0][1:]==[2,9,5,18,5,12,1,14,8,20,15,39,12,44]
    assert supports[-1][1:]==[2,9,2,12,2,4,0,9,2,10,8,30,8,26]
    save('support.csv','partition E_gain E_risk W_gain W_risk noPrior_gain noPrior_risk '
         'priorOnly_gain priorOnly sameOnly_gain sameOnly both_gain both neither_gain neither',supports)
    save('results.csv','partition mean first second E W uniqueE uniqueW both unmatched total min4',summary)
    save('pairs.csv','partition fromYear westEast E_labels E_den E_gain W_labels W_den W_gain difference',details)
    save('events.csv','partition fromYear destination gained eastHits westHits',events)

if __name__=='__main__':
    main()
