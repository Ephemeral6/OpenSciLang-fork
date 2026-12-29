"""Copy the unchanged NOAA inputs from collective-answer-loss, then verify local locks."""
import hashlib,sys,json
from pathlib import Path

def main(folder):
    total=0
    for path in ("initial-lock.json","tool-lock.json"):
        data=json.loads(Path(path).read_bytes())
        for name,h in data["sha256"].items():
            if name in ("build.py","primary-dev.json","secondary-dev.json") and not Path(name).exists():
                b=(folder/name).read_bytes()
                assert hashlib.sha256(b).hexdigest()==h
                with Path(name).open("xb") as f:f.write(b)
            assert Path(name).name==name and hashlib.sha256(Path(name).read_bytes()).hexdigest()==h,name
            total+=1
    print("Checked",total,"file digests. This does not certify the timestamps.")
if __name__=="__main__":main(Path(sys.argv[1]) if len(sys.argv)>1 else Path("..","collective-answer-loss"))
