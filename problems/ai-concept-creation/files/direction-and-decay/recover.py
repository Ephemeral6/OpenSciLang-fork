"""Copy only listed files from public sibling folders. Does not execute them."""
from pathlib import Path
import hashlib,json,sys,re
def run(parent):
    for k,names in json.loads(Path("parents.json").read_bytes()).items():
        assert re.fullmatch("[a-z0-9-]+",k)
        for name,h in names.items():
            assert re.fullmatch("[a-zA-Z0-9_][.a-zA-Z0-9_-]+",name)
            p=Path(name)
            b=Path(parent,k,name).read_bytes()
            assert hashlib.sha256(b).hexdigest()==h,name
            if not p.exists():
                with p.open("xb") as f:f.write(b)
            assert p.read_bytes()==b
        print(k,len(names))
if __name__=="__main__":run(sys.argv[1] if len(sys.argv)>1 else "..")
