"""Retrieve the five fixed Zenodo releases as archives. Do not unpack executables."""
from pathlib import Path
from urllib.request import urlopen
import hashlib
import sys
import zipfile

BASE = "https://zenodo.org/records/22769112/files/"
CASES = {"180":181,"550":549,"1K":998,"2K":2001,"5K":5197}
CHECK = {"180":(3948024,"f458fe6f0c3c2b3eba5588b17580b8d5"),
         "550":(11278715,"3e392be4baef83cdd293771a2e825ebf"),
         "1K":(25993623,"3727a2aa85549205fc22750ba78f37ca"),
         "2K":(103228440,"4b3781345a85d3696520531bfaaf4083"),
         "5K":(274623878,"bd59ab53104c80bc876759372d8fab2e")}


def filename(c):
    return f"Retau_{c}.zip"


def verify(path,c):
    n,md=CHECK[c]
    assert path.stat().st_size==n
    h=hashlib.md5(usedforsecurity=False)
    g=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1<<20),b""):
            h.update(chunk)
            g.update(chunk)
    if h.hexdigest()!=md:
        raise ValueError("file checksum differs from Zenodo")
    return g.hexdigest()


def get(folder,c):
    path=folder/filename(c)
    if not path.exists():
        tmp=path.with_suffix(".part")
        with urlopen(BASE+path.name+"?download=1", timeout=120) as response,tmp.open("wb") as f:
            while block:=response.read(1<<20):
                if f.tell()+len(block)>CHECK[c][0]:
                    raise ValueError("file larger than catalogued size")
                f.write(block)
        verify(tmp,c)
        tmp.rename(path)
    print(c,path.stat().st_size,verify(path,c),flush=True)
    with zipfile.ZipFile(path) as archive:
        files=archive.infolist()
        assert len(files)<500 and sum(i.file_size for i in files)<2_000_000_000
        assert archive.testzip() is None
        print(c,len(files),sum(i.file_size for i in files),flush=True)


if __name__=="__main__":
    output=Path(sys.argv[1])
    output.mkdir(parents=True,exist_ok=True)
    for c in (sys.argv[2:] or CASES):
        get(output,c)
