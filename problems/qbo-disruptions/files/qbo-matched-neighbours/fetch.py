"""Optional convenience for retrieving the 67 public IGRA station files.
The live archive changes. Never replace an existing file. Verify the analysis
window independently by comparing new sites.csv window hashes with this record.
"""
import argparse
import csv
from pathlib import Path
import re
from urllib.request import urlopen
from zipfile import ZipFile

ORIGIN="https://www.ncei.noaa.gov/pub/data/igra/"


def manifest():
    with Path(__file__).with_name("sites.csv").open(encoding="utf8") as fp:
        codes=[r["station"] for r in csv.DictReader(fp)]
    assert len(set(codes))==len(codes)==67
    assert all(re.fullmatch(r"[A-Z]{2}M\d{8}",c) for c in codes)
    return ["igra2-station-list.txt"]+["data/data-por/"+c+"-data.txt.zip" for c in codes]


def main(out,download):
    if download:
        out.mkdir(exist_ok=True,parents=True)
    missing=[]
    for item in manifest():
        name=item.rsplit("/",1)[-1]
        file=out/name
        if not file.is_file() and download:
            with urlopen(ORIGIN+item,timeout=150) as response:
                data=response.read(100_000_001)
            if len(data)>100_000_000:
                raise ValueError("Unexpected file size")
            with file.open("xb") as f:
                f.write(data)
        if not file.is_file():
            missing.append(name)
        elif name.endswith(".zip"):
            with ZipFile(file) as z:
                assert z.namelist()==[name[:-4]]
    print("Missing",len(missing),*missing)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ap=argparse.ArgumentParser()
    ap.add_argument("folder",type=Path)
    ap.add_argument("--download",action="store_true")
    a=ap.parse_args()
    main(a.folder,a.download)
