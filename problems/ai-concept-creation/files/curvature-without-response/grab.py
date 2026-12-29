"""Copy a single scheduled candidate snapshot on explicit host request.
Read model.py only. Never imports, launches or evaluates a participant source."""
import hashlib,sys,json,datetime as dt
from pathlib import Path
def utc(t):return dt.datetime.strptime(t,"%Y-%m-%d %H:%M:%S UTC").replace(tzinfo=dt.timezone.utc)
def collect(wave,minute,sessions):
    assert wave in (3,4) and minute in (3,7,12,17)
    assert sorted(sessions)==["L"+str(wave)+str(i) for i in range(1,7)]
    origin=min(utc(v["start"]) for v in sessions.values())
    p=Path("snapshots")
    p.mkdir(exist_ok=True)
    filename=p/("visit-"+str(wave)+"-"+str(minute)+".json")
    if filename.exists():
        return json.loads(filename.read_bytes())
    r={}
    for k,v in sessions.items():
        now=dt.datetime.now(dt.timezone.utc)
        age=(now-origin).total_seconds()
        own=(now-utc(v["start"])).total_seconds()
        z=r[k]=dict(utc=now.isoformat(),batch_seconds=round(age,3),seconds=round(own,3),on_window=abs(age-minute*60)<=60)
        if v["stop"]!=None:
            z["state"]="returned"
            continue
        src=Path("rooms",k,"model.py")
        if not src.exists():
            z["state"]="absent"
            continue
        try:data=src.read_bytes()
        except OSError:
            z["state"]="unreadable"
            continue
        sha=hashlib.sha256(data).hexdigest()
        name=k+"-"+sha+".txt"
        folder=p/"saved"
        folder.mkdir(exist_ok=True)
        if not (folder/name).exists():
            with (folder/name).open("xb") as f:f.write(data)
        assert (folder/name).read_bytes()==data
        z.update(state="sampled",sha256=sha,n=len(data))
    value=dict(wave=wave,minute=minute,origin=origin.isoformat(),records=r)
    with filename.open("xb") as f:f.write((json.dumps(value,indent=1)+"\n").encode("utf8"))
    return value
if __name__=="__main__":
    print(json.dumps(collect(int(sys.argv[1]),int(sys.argv[2]),json.loads(sys.stdin.read()))))
