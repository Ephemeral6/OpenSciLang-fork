"""Portable primitives for local pilot."""
from pathlib import Path
import json,hashlib,sys,os,math,csv,datetime
for var in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[var]='1'
import numpy as np
sys.path.insert(0,'input')
import water
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(path):return hashlib.sha256(Path(path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()
def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,ensure_ascii=True,separators=(',',':'),allow_nan=False).encode('ascii')).hexdigest()
def read(path):return json.loads(Path(path).read_text(encoding='utf8'))
def save(path,data,lock=False):
    with open(path,'x' if lock else 'w',encoding='utf8',newline='\n') as f:json.dump(data,f,ensure_ascii=False,indent=2,allow_nan=False);f.write('\n')
def rows(path):
    with open(path,encoding='utf8') as f:return list(csv.DictReader(f))
def table(path,data):
    with open(path,'w',newline='',encoding='utf8') as f:
        writer=csv.DictWriter(f,fieldnames=list(data[0]));writer.writeheader();writer.writerows(data)
def coord(id):
    raw=Path('xyz',id+'.xyz').read_text(encoding='ascii').splitlines()
    x=np.array([[float(y) for y in line.split()[1:4]] for line in raw[2:]])
    assert x.shape==(int(raw[0]),3) and np.all(np.isfinite(x))
    return x.reshape(-1,3,3)
def write_xyz(path,x,model='tip4p'):
    lines=[str(len(x)*3),'model='+model]
    lines.extend(name+' '+' '.join(format(float(y),'.16g') for y in p) for a in x for name,p in zip('OHH',a))
    Path(path).write_text('\n'.join(lines)+'\n',encoding='ascii',newline='\n')
