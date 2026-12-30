"""Pure Python scoring and feature encoding; the old wire format is extended by opcode 6."""
from fractions import Fraction as F
from pathlib import Path
import json,sys,hashlib,datetime,csv,struct
sys.path.insert(0,'input')
import draw
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def read(name):return json.loads(Path(name).read_text(encoding='utf8'))
def sha(name):return hashlib.sha256(Path(name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()
def rows(name):
    with open(name,encoding='utf8') as f:return list(csv.DictReader(f))
ops=['one','c1','c2','c3','c1_sq','q4','q23']
def values(s):
    n=len(s)
    d=[1 if i=='+' else -1 for i in s]
    t=[a*b for a,b in zip(d,d[1:]+d[:1])]
    avg=lambda x:F(sum(x),n)
    co=lambda v,k:avg(v[i]*v[(i+k)%n] for i in range(n))
    a=avg(t)
    return [F(1),a,co(d,2),co(d,3),a*a,co(t,2),co(t,3)]
def digest(w):
    pairs=[[name,int(v)] for name,v in zip(ops,w) if v]
    payload=bytes([len(pairs)])+b''.join(struct.pack('>Bq',ops.index(name),v) for name,v in pairs)
    return dict(weights=list(map(int,w)),terms=pairs,bytes=len(payload),sha256=hashlib.sha256(payload).hexdigest())
def prediction(w,x):
    return sum(v*y for v,y in zip(w,x))/10**12
def train():
    a=[(r['hagg'],F(r['layer'])) for r in rows('input/layers.csv')]
    a.extend((r['hagg'],F(int(r['Elo'])+int(r['Ehi']),2*10**18)) for r in rows('input/refined.csv'))
    assert len(a)==2561 and max(len(s) for s,e in a)==16
    return a
