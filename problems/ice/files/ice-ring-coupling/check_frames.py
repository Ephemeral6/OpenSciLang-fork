"""Official water.py checks for every distinct coordinate frame."""
import re,sys,subprocess,importlib.util
from pathlib import Path
from time import perf_counter
from collections import Counter
from coupling import read,frames,write_csv,edges


def run(program,out):
    tic=perf_counter()
    loader=importlib.util.spec_from_file_location("water",program)
    water=importlib.util.module_from_spec(loader)
    loader.loader.exec_module(water)
    p=subprocess.run([sys.executable,"-B",str(program.resolve()),"check","coupled.xyz"],
                     cwd=out,capture_output=True,check=True)
    log=p.stdout.decode("utf8").replace("\r\n","\n")
    (out/"water-check.txt").write_bytes(log.encode("utf8"))
    assert "NOT VALID" not in log
    lines=[]
    for t in log.splitlines():
        if "not relaxed" in t:
            lines[-1][1]=True
        else:
            assert "E =" in t,t
            lines.append([t,False])
    print(len(lines),"checks",perf_counter()-tic,flush=True)
    records={r['frame']:r for r in read(out/'states.csv')}
    assert len(records)==len(lines)==576
    rows=[]
    for (name,x),(model,mols),(s,warning) in zip(frames(out/'coupled.xyz'),water.read(out/'coupled.xyz'),lines,strict=True):
        t=records[name]
        m=re.search(r"E = ([-0-9.]+).*hydrogen bonds (\d+) .*largest group (\d+)",s)
        assert model=="tip4p" and m
        diff=abs(float(t['energy'])-float(m[1]))
        g=set(water.bonds(mols))
        assert len(g)==int(m[2]) and g==set(edges(x))
        rows.append(dict(frame=name,policy=t['policy'],state=t['state'],absolute_error=diff,
                         bonds=len(g),core=int(m[3]),warning=int(warning)))
    assert len({r['frame'] for r in rows})==576
    write_csv(out/'checked.csv',rows)
    print(Counter((r['policy'],r['state']) for r in rows if r['warning']))
    print('largest error',max(r['absolute_error'] for r in rows),'wall',perf_counter()-tic)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run(*map(Path,sys.argv[1:3]))
