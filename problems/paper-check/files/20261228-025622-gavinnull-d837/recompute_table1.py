# Independent exact recomputation of Saeed et al., Materials 15(3):1002 (2022), Table 1
# Values transcribed from Europe PMC fullTextXML (PMC8840265) and MDPI HTML; both identical.
from fractions import Fraction as F
from itertools import combinations
from statistics import median
import math

t = ['11.05','11.06','11.04','11.06','10.06']
W = ['16.43','16.27','16.35','16.39','16.37']
P = ['1309.12','1919.30','968.43','1209.40','1136.79']
printed = {'t':'11.05','W':'16.32','P':'1228.79'}
cols = {'t':t,'W':W,'P':P}

def r2(x):  # round half up to 2 dp, exact
    q = x*100; n = math.floor(q + F(1,2)); return F(n,100)
def s(x): return f'{float(x):.6f}'

print('== column means (exact)')
for k,v in cols.items():
    m = sum(F(x) for x in v)/5
    pr = F(printed[k])
    print(k, 'sum', s(sum(F(x) for x in v)), 'mean', s(m), 'round2', s(r2(m)), 'printed', printed[k],
          'diff', s(m-pr), 'strict', r2(m)==pr, 'loose(<=0.01)', abs(m-pr)<=F(1,100))

print('== positive control: mean rounds to printed if t5=11.06?', s(r2((sum(F(x) for x in t)-F('10.06')+F('11.06'))/5)))

print('== other statistics')
for k,v in cols.items():
    f = sorted(float(x) for x in v); pr=float(printed[k])
    med = median(f); trim = sum(f[1:-1])/3
    geo = math.exp(sum(math.log(x) for x in f)/5); har = 5/sum(1/x for x in f)
    print(k, 'median', med, 'trim1', round(trim,4), 'geo', round(geo,4), 'harm', round(har,4), 'printed', pr)

print('== subsets whose mean rounds to printed (31 non-empty subsets)')
for k,v in cols.items():
    hits=[]
    for r in range(1,6):
        for c in combinations(range(5),r):
            m = sum(F(v[i]) for i in c)/r
            if r2(m)==F(printed[k]) or abs(m-F(printed[k]))<=F(1,100): hits.append((tuple(i+1 for i in c), s(m)))
    print(k, hits)

print('== leave-one-out means')
for k,v in cols.items():
    print(k, [s(r2((sum(F(x) for x in v)-F(v[i]))/4)) for i in range(5)])

print('== single-value typo: value needed at each position so that mean rounds to printed (interval)')
for k,v in cols.items():
    pr = F(printed[k]); tot = sum(F(x) for x in v)
    for i in range(5):
        lo = 5*(pr-F(1,200)) - (tot-F(v[i])); hi = 5*(pr+F(1,200)) - (tot-F(v[i]))
        print(k, i+1, 'printed', v[i], 'needed in [', s(lo), ',', s(hi), ')')

print('== single-digit substitutions / adjacent swaps that make the strict match')
for k,v in cols.items():
    pr = F(printed[k]); found=[]
    for i,x in enumerate(v):
        cands=set()
        for j,ch in enumerate(x):
            if ch.isdigit():
                for d in '0123456789':
                    if d!=ch: cands.add(x[:j]+d+x[j+1:])
        for j in range(len(x)-1):
            if x[j].isdigit() and x[j+1].isdigit() and x[j]!=x[j+1]:
                cands.add(x[:j]+x[j+1]+x[j]+x[j+2:])
        for c in cands:
            vv = list(v); vv[i]=c
            if r2(sum(F(y) for y in vv)/5)==pr: found.append((i+1,x,c))
    print(k, found)

print('== strength route: mean of P/(t*W), folded back by printed-average area and by mean area')
sig = [F(P[i])/(F(t[i])*F(W[i])) for i in range(5)]
ms = sum(sig)/5
print('stresses MPa', [round(float(x),4) for x in sig], 'mean', s(ms))
print('mean stress * 11.05*16.32 =', s(ms*F('11.05')*F('16.32')))
mt = sum(F(x) for x in t)/5; mw = sum(F(x) for x in W)/5
print('mean stress * mean t * mean W =', s(ms*mt*mw))
print('mean P / (11.05*16.32) =', s(sum(F(x) for x in P)/5/(F('11.05')*F('16.32'))), ' printed avg P/(11.05*16.32) =', s(F('1228.79')/(F('11.05')*F('16.32'))))

print('== negative control (injected error): change P2 1919.30->1519.30, expect mean 1228.61 not 1228.79')
vv=list(P); vv[1]='1519.30'; print(s(sum(F(x) for x in vv)/5))
