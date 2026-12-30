"""Re-score every frozen prediction with rational arithmetic; selected second enclosure.
The extra model R is labelled post-hoc. Verify captured LP solutions without SciPy."""
from evaluate import *
from collections import Counter
from cycles import edge_coefficients
def run():
    a=rows('intervals.csv');table=read('predictions.json')['all']
    models=read('fits.json')|read('proposal.json')
    scores=rows('scored.csv');stats=read('metrics.json')
    sel=set(read('selected.json'));candidates=read('cycle_bounds.json')['models']
    local=read('uniform.json')
    corr={'H-E':('H','E'),'J-G':('J','G'),'J-H':('J','H'),'H-G':('H','G')}
    extra=[]
    for i,(row,rec) in enumerate(zip(a,scores)):
        x=values(row['hagg'])
        l,h=int(row['Elo']),int(row['Ehi'])
        rd=prediction(models['R']['weights'],x)*SCALE
        extra.append((max(0,math.floor(max(rd-h,l-rd))),math.ceil(max(h-rd,rd-l)),row['hagg']))
        for left,right in corr.values():
            v=prediction(models[left]['weights'],x)*SCALE
            w=prediction(models[right]['weights'],x)*SCALE
            if min(abs(v+w-2*l),abs(v+w-2*h))<4*(h-l) or (v+w-2*l)*(v+w-2*h)<=0:sel.add(i)
    for part in [range(2055),range(2055,5940)]:sel.add(max(part,key=lambda i:extra[i][1]))
    print('additional checks',len(sel),flush=True)
    import certify as c,bound as b
    c.M=b.M=96;c.Z=b.Z=c.R('0.81645')
    T=c.precompute();c.stiffness(T);poly=b.polys(T)
    cs=Path('centers.txt').read_text().splitlines()
    tight=[]
    for i in sorted(sel):
        s,*v=cs[i].split()
        assert s==a[i]['hagg']
        el,eh,_,_=b.certify_word(s,int(v[0]),list(map(int,v[1:])),poly)
        l,h=max(int(a[i]['Elo']),b.low(el)),min(int(a[i]['Ehi']),b.high(eh))
        assert l<=h
        a[i]['Elo']=l;a[i]['Ehi']=h
        tight.append(dict(index=i,hagg=s,lo=l,hi=h))
    csvout('tight.csv',tight)
    # Independent direct Walsh evaluation on 1024 words.
    polys=[[0]*7 for _ in range(1024)]
    for j,m,z in local['energy']:
        assert 0<=j<=6 and 0<=m<1024
        for i in range(1024):polys[i][j]+=z*(-1)**((i&m).bit_count())
    grouped=defaultdict(list);lo=local['tail']+local['rounding']+local['optimization'];hi=local['tail']+local['rounding']
    for i,(r,rec) in enumerate(zip(a,scores)):
        s=r['hagg'];n=len(s)
        assert s==table[i]['hagg']==rec['hagg']
        t=[int(s[j]!=s[(j+1)%n]) for j in range(n)]
        ms=[sum((t[(j+k)%n]<<k) for k in range(10)) for j in range(n)]
        M=n-2*sum(t)
        # recompute c3, q4 and q23 directly from raw signs, without pilot.feature()
        def prod(pos):return sum((-1)**sum(s[(i+j)%n]=='-' for j in pos) for i in range(n))
        ix=[n*n,M*n,n*prod([0,2]),n*prod([0,3]),M*M,n*prod([0,1,2,3]),n*prod([0,1,3,4])]
        P=F(sum(sum(polys[m][j] for m in ms)*M**j*n**(6-j) for j in range(7)),n**7)
        l,h=int(r['Elo']),int(r['Ehi'])
        assert P-lo<=10000*h and P+hi>=10000*l
        e={}
        for key,law in models.items():
            point=F(sum(x*y for x,y in zip(ix,law['weights'])),n*n*10**12)
            if key!='R':
                assert str(point)==table[i]['pred'][key]
                assert abs(point-F(rec['E3'])-F(rec[key+'_error']))<F(1,10**21)
            y=point*SCALE
            e[key]=(max(0,math.floor(max(l-y,y-h))),math.ceil(max(h-y,y-l)),float(point-F(rec['E3'])),y)
            if key in candidates:assert e[key][1]*10000<=candidates[key]['max_bound']
        for g in (str(n),'all'):grouped[g].append((s,e,l,h))
    doc={}
    for name,group in grouped.items():
        scores2={}
        for k in models:
            x=[v[k] for _,v,_,_ in group]
            best=max(range(len(group)),key=lambda i:x[i][1])
            scores2[k]=dict(maximum=[max(z[j] for z in x) for j in (0,1)],
                             rms=[math.isqrt(sum(z[j]**2 for z in x)//len(x))+j for j in (0,1)],
                             worst=group[best][0],unique=all(i==best or z[1]<x[best][0] for i,z in enumerate(x)),
                             over1e10=[sum(z[j]>100000000 for z in x) for j in (0,1)])
        pairs={}
        for label,(left,right) in corr.items():
            # d_right^2-d_left^2=(right-left)(right+left-2true)
            wins=loss=ties=0
            for s,e,l,h in group:
                a0=e[left][3];b0=e[right][3]
                vals=[(b0-a0)*(a0+b0-2*y) for y in (l,h)]
                if min(vals)>0:wins+=1
                elif max(vals)<0:loss+=1
                elif a0==b0:ties+=1
            pairs[label]=[wins,loss,ties,len(group)-wins-loss-ties]
        doc[name]=dict(scores=scores2,pairs=pairs)
        print(name,pairs,[(k,scores2[k]['maximum']) for k in ('H','J','R')],flush=True)
    save('crosscheck.json',doc)
if __name__=='__main__':run()
