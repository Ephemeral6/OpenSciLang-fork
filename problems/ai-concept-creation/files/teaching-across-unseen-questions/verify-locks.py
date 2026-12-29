"""Compare the sealed checks and the public spelling of the ASCII date matcher."""
from pathlib import Path
import json,hashlib
def digest(b):return hashlib.sha256(b).hexdigest()
def main():
    public={}
    for p in ("students-lock.json","trace-lock.json"):
        block=json.loads(Path(p).read_bytes())
        for f,sha in block["sha256"].items():
            b=Path(f).read_bytes()
            if f=="crosscheck.py":
                # The only adaptation is the date expression on the line that
                # parses the numerical Beijing deadline from the prompt.
                raw=b.decode("utf8")
                old=[]
                for row in raw.splitlines(keepends=True):
                    if "limit=re.findall" in row:
                        assert row.count("[0-9]")==11
                        old.append(row.replace("[0-9]",r"\d"))
                    else:old.append(row)
                earlier="".join(old).encode("utf8")
                assert digest(earlier)==sha
                public[f]=dict(public=digest(b),prior=digest(earlier))
            else:
                assert digest(b)==sha,f
    print(public)
if __name__=="__main__":main()
