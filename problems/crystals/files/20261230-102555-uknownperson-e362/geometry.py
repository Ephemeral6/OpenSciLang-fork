"""Collect staged layer energies on short calibration and long extrapolation periods."""
import csv
from layers import *
import json

def run():
    table=read('predictions.json')['all']
    words=[r['hagg'] for r in table]
    results=[]; samples={}
    for n in [17,18]:
        W=[s for s in words if len(s)==n]
        samples[n]=[]
        for start in range(0,len(W),100):
            block=W[start:start+100]
            # Same reference stiffness for every word of a given period.
            ref='+'*n
            model=Layers([ref]+block)
            cols,z,g,H=model.compute()
            for i,s in enumerate(block,1):
                row={'hagg':s,'n':n,**{k:v[i] for k,v in cols.items()}}
                results.append(row)
                samples[n].append(dict(s=s,z=z[i].tolist(),g=g[i].tolist()))
        print(n,len(W),max(row['layer_grad'] for row in results),flush=True)
    with open('stages.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(results[0]))
        w.writeheader();w.writerows(results)
    Path('profiles.json').write_text(json.dumps(samples,separators=(',',':')),encoding='ascii')
    with open('centers.txt','w',newline='\n') as f:
        for row,item in zip(results,[e for group in samples.values() for e in group]):
            if row['n']<17: continue
            assert row['hagg']==item['s']
            q=10**12
            print(item['s'],round(q*row['layer_a']**-6),*(round(q*z) for z in item['z']),file=f)
    print('all',len(results),now())
if __name__=='__main__':run()
