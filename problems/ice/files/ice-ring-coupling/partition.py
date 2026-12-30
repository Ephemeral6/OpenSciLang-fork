"""Independent split by interacting molecule groups at each archived geometry."""
from pathlib import Path
from statistics import median
import sys
import numpy as np
from coupling import read,frames,write_csv,POLICIES,STATES,mixed
from compare import summary

LABELS=('AA','AB','BB','AR','BR','RR')


def matrix(mols,r):
    # Direct distances on the coordinates as saved. Rebuild the negative site alone.
    o,h,k=mols.transpose(1,0,2)
    d=h+k-2*o
    m=o+.15*d/np.linalg.norm(d,axis=1)[:,None]
    i,j=np.triu_indices(len(o),k=1)
    category=np.full(len(o),2)
    for t,z in enumerate(('first','last')):
        category[list(map(int,r[z].split()))]=t
    sums=category[i]+category[j]
    # (A,A)=0, (A,B)=1, (B,B)=2, (A,R)=3, (B,R)=4, (R,R)=5
    group=sums+(np.maximum(category[i],category[j])==2)
    assert np.all(np.bincount(group,minlength=6)>0)
    def inv(x,y):
        return 1/np.sqrt(((x[i]-y[j])**2).sum(axis=1))
    r6=inv(o,o)**6
    lj=(2510400*r6-2552.24)*r6
    sites=[(h,.52),(k,.52),(m,-1.04)]
    charge=sum(1389.3526*q*s*inv(u,v) for u,q in sites for v,s in sites)
    return np.array([np.bincount(group,weights=values,minlength=6) for values in (charge,lj)])


def run(out):
    meta=read(out/'selection.csv')
    panel={t['trial']:{} for t in meta}
    for t in read(out/'contrasts.csv'):
        t['value']=float(t['value'])
        t['ref']=float(t['ref'])
        t['error']=float(t['error'])
        t['exact']=int(t['exact'])
        t['abnormal']=int(t['abnormal'])
        panel[t['trial']][t['policy']]=t
    s={(r['trial'],r['policy'],r['state']):r for r in read(out/'states.csv')}
    coordinates=dict(frames(out/'coupled.xyz'))
    parts=[]
    emax=0.
    for r in meta:
        key=r['trial']
        for policy in POLICIES:
            g=[s[key,policy,k] for k in STATES]
            val=[matrix(coordinates[x['frame']],r) for x in g]
            emax=max(emax,max(abs(float(z.sum())-float(t['energy'])) for t,z in zip(g,val)))
            comp=mixed(val)
            value=panel[key][policy]['value']
            record=dict(trial=key,sample=r['sample'],policy=policy,interaction=value)
            for i,name in enumerate(('charge','lj')):
                record[name]=float(comp[i].sum())
                record.update({name+'_'+key:float(z) for key,z in zip(LABELS,comp[i])})
            record.update(between=float(comp[:,1].sum()),environment=float(comp[:,3:].sum()),
                          within=float(comp[:,[0,2]].sum()),residual=float(comp.sum()-value))
            parts.append(record)
    write_csv(out/'partition.csv',parts)
    print('energy max',emax,'interaction max',max(abs(x['residual']) for x in parts))
    for lev in POLICIES:
        z=[t for t in parts if t['policy']==lev and t['sample']=='main']
        print(lev,'same signs',sum(t['between']*t['interaction']>0 for t in z),
              'opposite terms',sum(t['charge']*t['lj']<0 for t in z),
              'median absolute',[(k,round(median(abs(t[k]) for t in z),7))
                     for k in ('interaction','charge','lj','within','between','environment')])
    print('all switches',[(t['trial'],t['charge'],t['lj'],t['between'],t['within'],t['environment'])
                            for t in parts if t['sample']=='switch' and t['policy']=='full'])
    main={key:t for key,t in panel.items() if t['full']['sample']=='main'}
    tests=[('all',list(main)),('omit_largest',[k for k in main if k!='90i-12-25']),
           ('same_graph',[k for k,g in main.items() if all(g[h]['exact'] for h in POLICIES)]),
           ('normal',[k for k,g in main.items() if not any(g[h]['abnormal'] for h in POLICIES)])]
    for tag in sorted({t['tag'] for t in meta}):
        tests.append(('omit_'+tag,[k for k in main if not k.startswith(tag+'-')]))
    rows=[]
    for name,keys in tests:
        for p in ('zero',*POLICIES):
            rows.append(dict(subset=name,policy=p,**summary([main[k][p] for k in keys])))
    write_csv(out/'sensitivity.csv',rows)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(Path(sys.argv[1]))
