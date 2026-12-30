"""Assemble all repaired results, certify scores, and compare frozen laws."""
from models import *
import gzip,math
from collections import defaultdict
SCALE=10**18
def save(path,d):Path(path).write_text(json.dumps(d,indent=2,allow_nan=False),encoding='ascii')
def csvout(name,data):
    with open(name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def records():
    fixes={(r['hagg'],r['i']):r for r in map(json.loads,gzip.open('repairs.jsonl.gz','rt'))}
    for i,obj in enumerate(map(json.loads,gzip.open('endpoints.jsonl.gz','rt'))):
        s=obj['hagg']
        for j,x in enumerate(obj['tries']):
            if (s,j) in fixes:
                fix=fixes.pop((s,j))
                assert x['start']==fix['start'] and (x['gradient']>=1e-8 or abs(x['split'])>=2e-11)
                obj['tries'][j]=fix
        yield i,s,obj['tries']
    assert not fixes
def measure():
    table=read('predictions.json')['all']
    fits=read('freeze.json')['frozen']
    intervals=rows('intervals.csv')
    stage=rows('stages.csv')
    assert len(table)==len(stage)==len(intervals)==5940
    data=[];limits=[]
    for i,s,attempts in records():
        a=intervals[i]
        assert s==table[i]['hagg']==a['hagg']==stage[i]['hagg']
        v=values(s)
        energies=[q['E'] for q in attempts]
        assert len(attempts)==3
        e=min(energies);l=int(a['Elo']);h=int(a['Ehi'])
        rec=dict(hagg=s,period=len(s),E3=e,Eplanar=stage[i]['layer'],spread=max(energies)-e,
            grad=max(q['gradient'] for q in attempts),split=max(abs(q['split']) for q in attempts),
            dist=max(0,l/SCALE-e,e-h/SCALE),**{u:str(v[j]) for j,u in enumerate(ops) if j})
        assert rec['spread']<2e-11 and rec['grad']<1e-8 and rec['split']<2e-11 and abs(e-float(rec['Eplanar']))<2e-11
        lim={}
        for k,law in fits.items():
            p=prediction(law['weights'],v)
            assert p==F(table[i]['pred'][k])
            rec[k+'_error']=float(p-F(str(e)))
            z=p*SCALE
            lim[k]=[max(0,math.floor(max(z-h,l-z))),math.ceil(max(z-l,h-z))]
        limits.append(lim);data.append(rec)
    assert len(data)==5940
    csvout('scored.csv',data)
    stats={};selected=set()
    for key,I in [('17',range(2055)),('18',range(2055,5940)),('all',range(5940))]:
        selected.update([I[0],I[1],I[-2],I[-1]])
        block=dict(n=len(I),metrics={},pairs={})
        for k,law in fits.items():
            errs=[abs(data[i][k+'_error']) for i in I]
            worst=max(I,key=lambda i:limits[i][k][1])
            if k in ('J','H','G','E'):selected.add(worst)
            endpoints=[[limits[i][k][j] for i in I] for j in (0,1)]
            block['metrics'][k]=dict(max_abs=max(errs),rmse=math.sqrt(math.fsum(y*y for y in errs)/len(I)),
                max_ball=[max(v) for v in endpoints],rms_ball=[math.isqrt(sum(x*x for x in v)//len(I))+j for j,v in enumerate(endpoints)],
                bytes=law['bytes'],worst=data[worst]['hagg'],
                unique=all(i==worst or limits[i][k][1]<limits[worst][k][0] for i in I))
        for a,b in [('H','E'),('J','G'),('H','G'),('J','H'),('J','E_old'),('H','drop'),('J','E')]:
            lo=lambda i:limits[i][b][0]-limits[i][a][1]
            hi=lambda i:limits[i][b][1]-limits[i][a][0]
            better=sum(lo(i)>0 for i in I);worse=sum(hi(i)<0 for i in I)
            rev=min(I,key=lo)
            selected.add(rev)
            block['pairs'][a+'-'+b]=dict(first_better=better,second_better=worse,unresolved=len(I)-better-worse,
                first_better_2u=sum(lo(i)>40000000 for i in I),second_better_2u=sum(hi(i)<-40000000 for i in I),
                largest_reversal=data[rev]['hagg'],max_ratio=block['metrics'][b]['max_abs']/block['metrics'][a]['max_abs'])
        stats[key]=block
    save('metrics.json',stats)
    pairs={}
    for names in [('c1','c2','q4'),('c1','c2','q4','c3'),('c1','c2','q4','q23'),('c1','c2','q4','q23','c3')]:
        groups=defaultdict(list)
        for i,r in enumerate(data): groups[tuple([r['period']]+[r[x] for x in names])].append(i)
        sp=[]
        for k,inds in groups.items():
            low=lambda j:int(intervals[j]['Elo'])
            high=lambda j:int(intervals[j]['Ehi'])
            x=min(inds,key=high);y=max(inds,key=low)
            sp.append((low(y)-high(x),max(map(high,inds))-min(map(low,inds)),x,y,k))
        width,_,x,y,f=max(sp)
        selected.update([x,y])
        pairs['+'.join(names)]=dict(features=f,classes=len(groups),minimax=[width//2,(max(v[1] for v in sp)+1)//2],
          words=[data[x]['hagg'],data[y]['hagg']],q23=[data[x]['q23'],data[y]['q23']])
    save('collisions.json',pairs)
    save('selected.json',sorted(selected))
    summary={k:max(r[k] for r in data) for k in ['spread','grad','split','dist']}
    summary['planar']=max(abs(r['E3']-float(r['Eplanar'])) for r in data)
    save('consistency.json',summary)
    print(summary,len(selected))
if __name__=='__main__':measure()
