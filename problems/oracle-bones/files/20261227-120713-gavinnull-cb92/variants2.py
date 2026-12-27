import json,re,sys,random,statistics
d=json.load(open(sys.argv[1],encoding='utf-8'))
DAM='□'; L={'在','于','往'}; T={'[yo5h3]','[tq26t]'}
def num(p):
    m=re.fullmatch(r'H(\d+)',p); return int(m.group(1)) if m else None
def collect(L2,skip=(),hd=False):
    seg=[]
    for p,ls in d:
        n=num(p)
        if n is None and not (hd and p.startswith('HD')): continue
        for l in ls:
            for i,t in enumerate(l):
                if t==DAM or t in L or t in skip or (i and l[i-1]==DAM): continue
                seg.append((n,(l[i-1] if i else None) in L2))
    return seg
def show(lab,seg,band=True):
    tot=sum(m for _,m in seg); out=[lab,'all',tot,len(seg),round(tot/len(seg),4)]
    if band:
        x=[m for n,m in seg if n is not None and 7900<=n<=8299]; out+=['7900-8299',sum(x),len(x),round(sum(x)/len(x),4)]
    print(*out)
for L2 in (L,{'在','往'}):
    k=''.join(sorted(L2))
    seg=collect(L2); show(k+' Heji',seg)
    show(k+' Heji excl yo5h3,tq26t',collect(L2,T))
    show(k+' Heji+HD',collect(L2,hd=True),band=False)
    if L2==L:
        mx=max(n for n,_ in seg); mn=min(n for n,_ in seg)
        for seed in (1,2,3):
            rng=random.Random(seed); rs=[]
            for _ in range(200):
                lo=rng.randint(mn,mx-399); y=[m for n,m in seg if lo<=n<=lo+399]
                if len(y)>=300: rs.append(sum(y)/len(y))
            print(' seed',seed,'kept',len(rs),'median',round(statistics.median(rs),3),'>=0.161',sum(r>=0.161 for r in rs))
