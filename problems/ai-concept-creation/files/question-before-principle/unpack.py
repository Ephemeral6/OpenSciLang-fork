"""Verify the early public commitment and recover only the 16 scored programs.
This file does not import or execute them. Run in a clean private copy.
"""
from pathlib import Path
import json
import csv
import argparse
from hashlib import sha256


def digest(buf):
    return sha256(buf).hexdigest()


def require(condition,key):
    if not condition:
        raise ValueError("Mismatch: "+str(key))


def main(root,check):
    archive=json.loads(Path("submissions.json").read_bytes())
    allow=json.loads(Path("reviewed.json").read_bytes())
    initial=json.loads(Path("first_lock.json").read_bytes())
    names=[f"{kind}{i}_{stage}.py" for kind in "PH" for i in range(1,5)
           for stage in ("v1","final")]
    require(set(names)==set(allow),"reviewed set")
    for key in ("protocol.zh.md","allocation.json","audit.py"):
        require(digest(Path(key).read_bytes())==initial[key],key)
    for i in range(1,5):
        for item in ("model.py","note.md","question.txt","lesson.txt"):
            k=f"P{i}-"+item
            source=f"P{i}_v1.py" if item=="model.py" else k
            require(digest(archive[source].encode("utf-8"))==initial[k],k)
    with (root/"qbo-singapore-layer-lead"/"months.csv").open(encoding="utf-8-sig",newline="") as f:
        data=list(csv.DictReader(f))
    train="".join(",".join(f"{int(r['U'+str(level)+'_10'])/10:.1f}"
       for level in (50,45,40,35,30))+"\n" for r in data[:240])
    require(digest(train.encode("ascii"))==initial["training"],"training csv")
    for key in names:
        contents=archive[key].encode("utf-8")
        require(digest(contents)==allow[key],key)
        path=Path(key)
        if path.is_symlink():
            raise ValueError("Refuse symbolic link")
        if path.exists():
            require(path.read_bytes()==contents,key)
    print("20 original commitments and 16 reviewed programs match.")
    if check:
        return
    for key in names:
        path=Path(key)
        if not path.exists():
            with path.open("xb") as f:
                f.write(archive[key].encode("utf-8"))
    print("Read all programs before running them.")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--root",type=Path,default=Path("../../../qbo-disruptions/files"))
    p.add_argument("--check",action="store_true")
    a=p.parse_args()
    main(a.root,a.check)
