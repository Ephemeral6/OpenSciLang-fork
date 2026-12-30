from models import *
import secrets
def save(path,data):
    with open(path,'x',encoding='ascii',newline='\n') as f:
        json.dump(dict(timestamp=now(),**data),f,indent=2);f.write('\n')
    print(path,sha(path))
def protocol():
    laws=read('fits.json')
    assert all(digest(rec['weights'])['sha256']==rec['sha256'] for rec in laws.values())
    assert laws['H']['bytes']==55 and laws['J']['bytes']==64
    files=[str(f.as_posix()) for f in sorted(Path('input').glob('*.*')) if f.is_file()]
    return dict(name='Round 3, P17+18; local single analyst GPT-6 (Codex).',
      files={name:sha(name) for name in files+['lock.py','models.py','fit.py','fits.json','layers.py','geometry.py','ewald3.py','runs.py','certify.py','bound.py']},
      frozen=laws,unit='1e-12 integer weights; q23=mean(t_i*t_(i+3)), t_i=s_i*s_(i+1); added opcode 6',
      training='P1-14 previous layer labels, P15-16 R2 certified interval midpoints. 2561 orbits. Uniform weights or Chebyshev LP, nearest integer coefficient. No labels for P17 or 18 seen. P17=2055 P18=3885.',
      primary='H vs refit E isolates q23; J vs G isolates q23 with c3 retained. Both predeclared; report each separately, compare also H vs same-size G, J vs H, E_old and H without q23. Primary target: lower worst error on EACH period. Never change weights after freeze. Secondary RMSE, wins, and max <=1e-10, sensitivity 2e-11.',
      reference='One atom per layer. V=r^-12-2 r^-6 per atom, pairs counted once. Same near-ideal branch as R2. All primitive orbits; no sampling. Independent 3D Ewald relaxations with 6+3N-3 DOF, nearest-bond preconditioner. Ideal plus 2 PCG64 perturbations as R2, new one-time seed after law freeze. No exclusions. Grad <1e-8 and split, restart and 2D planar gaps <2e-11. Any failures logged and inspected. Repo recompute first/last 2 per N, worst H,J,E,G and largest reversals.',
      proof='Primary mathematical target is box-minimizing near-ideal branch: u in [1.19080,1.19170], all z_i in [.81630,.81658], same registry; also check transverse stability. Finite P17+18 ball arithmetic; attempt arbitrary-period estimate including global strain mode, local tails and nonlinear response. No claim of global crystallization.')
def predictions():
    laws=read('freeze.json')['frozen']
    table=[]
    for n in [17,18]:
        for s in draw.words(n):
            x=values(s)
            table.append(dict(hagg=s,pred={k:str(prediction(v['weights'],x)) for k,v in laws.items()}))
    assert len(table)==5940
    return dict(freeze=sha('freeze.json'),seed=sha('seed.json'),all=table)
if __name__=='__main__':
    if sys.argv[1]=='freeze':save('freeze.json',protocol())
    elif sys.argv[1]=='predict':
        d=read('freeze.json');assert d==dict(timestamp=d['timestamp'],**protocol())
        save('seed.json',dict(freeze=sha('freeze.json'),seed=secrets.token_hex(16)))
        save('predictions.json',predictions())
    elif sys.argv[1]=='verify':
        d=read('freeze.json');a=read('predictions.json');b=read('seed.json')
        assert d['timestamp']<=b['timestamp']<=a['timestamp'] and b['freeze']==sha('freeze.json')
        assert d==dict(timestamp=d['timestamp'],**protocol()) and a==dict(timestamp=a['timestamp'],**predictions())
        print('Freeze and forecast verification passed.')
