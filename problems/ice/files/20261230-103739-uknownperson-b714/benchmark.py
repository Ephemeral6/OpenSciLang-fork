"""Exploratory process-CPU timing, end-to-end for preloaded coordinates."""
from reference import *
from features import score
from statistics import median
def main():
    rules=read('laws.json')
    cat=rows('catalog.csv')
    data=[r for r in cat if r['split']=='test' and r['id'] not in read('protocol.json')['exclude_from_new_scores_as_legacy']]
    assert len(data)==132
    # One representative from each group for timing of both scoring and reference.
    use=[min(r['id'] for r in data if r['group']==g) for g in sorted(set(r['group'] for r in data))]
    orig={r['id']:float(r['energy']) for r in rows('test_labels.csv')}
    ans=[]
    for id in use:
        x=coord(id)
        clock=time.process_time_ns
        rec={'id':id,'N':len(x)}
        for k,law in rules.items():
            score(x,law)
            z=[]
            for itr in range(3):
                start=clock()
                for j in range(60):value=score(x,law)
                z.append((clock()-start)*1.e-6/60)
            rec[k]=median(z)
        mol=x.tolist();sy=mbpol.System(mol);values=mbpol.flat(mol)
        try:
            from ctypes import c_int,c_double,byref
            output=c_double();nb=c_int(3*len(x));seq=(c_double*len(values))(*values)
            def single():
                sy.lib.get_energy_(seq,byref(nb),byref(output))
                return 4.184*output.value
            energy=single()
            rec['difference']=energy-orig[id]
            assert abs(rec['difference'])<.0002
            t=[]
            for k in range(3):
                t0=clock();single();t.append(1.e-6*(clock()-t0))
            rec['MBX_energy_only']=median(t)
        finally:sy.close()
        print(rec,flush=True);ans.append(rec)
    table('timing_ms.csv',ans)
if __name__=='__main__':main()
