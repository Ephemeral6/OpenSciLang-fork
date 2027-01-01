"""Python 3.8+. Public Table 1 and S1 p. 2, outdoor repeaters.
ID, R, degrees, printed successes, attempts, S1 successes.
https://doi.org/10.1098/rspb.2020.1326
https://ndownloader.figshare.com/files/24121738
"""
from math import comb
from itertools import combinations
from fractions import Fraction as F
from itertools import permutations
from functools import lru_cache
from collections import Counter

data = """
E101 .55 114.76 7 9 7
E103 .44 155.29 5 8 5
E111 .22 89.07 2 8 2
E104 .91 232.83 4 12 2
E109 .44 193.37 2 7 2
E108 .51 116.65 2 11 4
B105 .48 39.39 2 7 5
B104 .14 250.89 3 4 4
B142 .43 318.36 2 7 5
B103 .21 8.82 4 9 2
B117 .25 320.60 5 4 2
B111 .16 96.76 3 5 3
B106 .59 175.49 3 4 3
B109 .21 58.22 3 3 3
B146 .22 331.64 4 7 3
B115 .17 342.15 2 4 2
B102 .44 124.15 2 9 3
B100 .50 198.65 3 8 2
B144 .84 173.09 4 7 2
B110 .34 169.28 4 4 4
B124 .63 127.36 2 5 3
B133 .52 220.48 3 6 4
"""
groups = {'E': [], 'B': []}
printed = {'E': [], 'B': []}
hits = Counter()
diff = []
for row in data.strip().splitlines():
    i,r,d,t,n,k = row.split()
    t,n,k = map(int,(t,n,k))
    g = i[0]
    groups[g].append((k,n))
    printed[g].append(t)
    hits[g] += int(90 <= F(d) < 270 and F(r)>F(2,5))
    if t!=k:
        diff.append((i,t,k,n))
print('ID, printed, S1, attempts',diff)
assert len(diff)==13 and hits=={'E':5,'B':6}
assert [i for i,t,k,n in diff if t>n]==['B117']
E,B = [sorted(groups[g],key=lambda p:p[::-1]) for g in 'EB']
print('hits',hits)
en,bn = [[n for k,n in g] for g in (E,B)]
ek,bk = [[k for k,n in g] for g in (E,B)]
assert sorted(printed['E'])==sorted(ek)
main = sorted(printed['B'])
assert (sum(ek),sum(main),sum(bk))==(22,49,50)
cases = {'paired':bk,'free':bk,'printed':main}
for j in sorted(set(main)):
    a = main.copy()
    a[a.index(j)] += 1
    cases[f'{j}->{j+1}'] = a

def above(p,q):
    k,n = p
    j,m = q
    return k>=j and k*m>=j*n

def closures(paired):
    out = set()
    for ks in ([ek] if paired else set(permutations(ek))):
        pts = list(zip(ks,en))
        branch = 'fixed' if paired else ('short' if max(n for k,n in pts if k==2)<=8 else 'long')
        for mask in range(64):
            sub = {p for i,p in enumerate(pts) if mask>>i&1}
            U = tuple(sorted(p for p in sub if all(p==q or not above(p,q) for q in sub)))
            x = sum(any(above(p,q) for q in U) for p in pts)
            out.add((branch,x,U))
    return out

@lru_cache(None)
def minimum(ks,U):
    values = sorted(set(ks))
    cost = [[int(any(above((k,n),q) for q in U)) for k in values] for n in bn]
    @lru_cache(None)
    def solve(c):
        i = len(bn)-sum(c)
        if i==len(bn): return 0
        return min((cost[i][j]+solve(c[:j]+(r-1,)+c[j+1:])
                    for j,r in enumerate(c) if r and values[j]<=bn[i]),default=99)
    ans = solve(tuple(ks.count(k) for k in values))
    solve.cache_clear()
    return ans

free = closures(False)
for name,ks in cases.items():
    paired = name=='paired'
    h = sum(k>=5 for k in ks)
    lines = {'fixed':(16,F(11,3))} if paired else {'long':(16,F(14,3)), 'short':(14,F(14-h,4))}
    minima = {b:[99]*7 for b in lines}
    for b,x,U in (closures(True) if paired else free):
        y = sum(any(above(p,q) for q in U) for p in B) if paired else minimum(tuple(sorted(ks)),U)
        assert y>=4*x-10
        end,slope = lines[b]
        assert y>=end+slope*(x-6)
        minima[b][x] = min(minima[b][x],y)
    lower = min(end-slope for end,slope in lines.values())
    a = ek if paired else sorted(ek)
    c = Counter(ks)
    c[2] -= 2
    d = bk if paired else sorted(c.elements())+[2,2]
    assert sorted(d)==sorted(ks)
    assert all(k<=n for k,n in zip(a+d,en+bn))
    def score(k,n):
        if paired: return F(2,3)+F(k>=4,3)
        return F(3*int(4*k>=n)+int(k>=5),4)
    X,Y = [sum(score(k,n) for k,n in zip(v,w)) for v,w in [(a,en),(d,bn)]]
    assert X==5 and Y==lower
    print(name, {b:[v if v<99 else '-' for v in row] for b,row in minima.items()}, 'witness',X,Y,'B mean',Y/16)

# Independent Bernoulli examples conditional on eleven hits.
a = [4,7,2,2,2,5]
d = [2]*5+[3]*6+[5,5,4,4,4]
assert sorted(a)==sorted(ek) and sorted(d)==sorted(bk)
assert all(k<=n for k,n in zip(a+d,en+bn))
forced = [sum(above(p,(4,7)) or above(p,(5,12)) for p in zip(v,w))
          for v,w in [(a,en),(d,bn)]]
assert forced==[3,2]
for u,v,expected in [(0,0,F(24,323)),(*forced,F(37,136))]:
    m = 11-u-v
    A,C = 6-u,16-v
    num = sum(comb(A,j)*comb(C,m-j) for j in range(5-u,A+1))
    den = comb(A+C,m)
    assert F(num,den)==expected
    assert num==sum(s[4-u]<A for s in combinations(range(A+C),m))
    print('forced',u,v,'tail',num,den,expected)

# Rule C reverses the fraction direction at fixed k.
parts = [(sum(n >= 8 for k,n in rows),
          sum(n == 7 and k >= 3 for k,n in rows)) for rows in (E,B)]
assert parts == [(5,0),(3,3)]
assert tuple(map(sum,parts)) == (5,6)
rule_c = {r.split()[0] for r in data.strip().splitlines()
          if int(r.split()[4]) >= 8 or
          (int(r.split()[4]) >= 7 and int(r.split()[5]) >= 3)}
assert 'E111' in rule_c and 'E109' not in rule_c
print('Rule C (8+, qualifying 7) for E,B', parts)
