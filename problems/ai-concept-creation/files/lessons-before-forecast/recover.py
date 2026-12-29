"""Recover original archived inputs from the sibling record, never overwrite a different file.
Run from a fresh copy of this record's attachments. Review the programs first."""
from pathlib import Path
import hashlib,json,sys

def prepare(folder):
    checks=json.loads(Path("input-digests.json").read_bytes())
    assert set(checks)=={"build.py","trial.py","primary-dev.json","secondary-dev.json","alignment.py"}
    for name,expected in checks.items():
        p=Path(name)
        if not p.exists():
            b=(folder/name).read_bytes()
            assert hashlib.sha256(b).hexdigest()==expected,name
            with p.open("xb") as stream:stream.write(b)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==expected,name
    print("Verified",len(checks),"inputs from collective-answer-loss")

if __name__=="__main__":
    other=Path(sys.argv[1]) if len(sys.argv)>1 else Path("..","collective-answer-loss")
    prepare(other)
