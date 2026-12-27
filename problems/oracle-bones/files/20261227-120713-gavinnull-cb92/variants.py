import json,re,sys
from collections import defaultdict
d=json.load(open(sys.argv[1],encoding='utf-8'))
DAM='□'; L={'在','于','往'}
def num(p):
    m=re.fullmatch(r'H(\d+)',p); return int(m.group(1)) if m else None
V={'incl_initial':lambda l,i:True,'excl_initial':lambda l,i:i>0,
   'excl_initial_excl_LOC':lambda l,i:i>0 and l[i] not in L,
   'incl_initial_excl_LOC':lambda l,i:l[i] not in L}
for name,f in V.items():
  for L2 in (L,{'在','往'}):
    seg=[]
    for p,ls in d:
        n=num(p)
        if n is None: continue
        for l in ls:
            for i,t in enumerate(l):
                if t==DAM or (i and l[i-1]==DAM) or not f(l,i): continue
                seg.append((n,(l[i-1] if i else None) in L2))
    r=lambda lo,hi:[m for n,m in seg if lo<=n<=hi]
    x=r(7900,8299); tot=sum(m for _,m in seg)
    rows=[]
    for lo in range(0,42000,400):
        y=r(lo,lo+399)
        if len(y)>=300: rows.append((sum(y)/len(y),lo,sum(y),len(y)))
    rows.sort(reverse=True)
    print(name,''.join(sorted(L2)),'7900-8299',sum(x),len(x),'all',round(tot/len(seg),3),'nseg',len(rows),
          [(lo,'%d/%d'%(k,n),round(v,4)) for v,lo,k,n in rows[:3]])
# 兕 window
hp=defaultdict(set)
for p,ls in d:
    n=num(p)
    if n is None: continue
    for l in ls:
        for t in l:
            if t=='兕': hp[t].add(n)
ns=sorted(hp['兕']); print('兕 pieces',len(ns))
best=max(sum(1 for y in ns if a<=y<=a+30) for a in ns); print('兕 max in [a,a+30]',best)
