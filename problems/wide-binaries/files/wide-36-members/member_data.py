"""Frozen public inputs. No PDF or executable model is imported here."""
from pathlib import Path
from hashlib import sha256
import csv

ST="chae_2026_data.csv"
ARCH="gaia_purewb_3D_valueadded_basic75_corrected.csv"
OTHER="gaia_purewb_3D_valueadded_basic75.csv"
HASH={
    ST:"8a7159b96230de4cd9d3fa43ba1cbf0451d1f25a159f50ae54568cd013029192",
    ARCH:"605f002a4d576d9856bbca549a09f97b58044919088394a85ff58e60e604299c",
    OTHER:"f871a3f8e91b6b8d1b759b9e65f1a812586d876185b93883d3bd0eccaed9f477"}
PDF_HASH=[
    "fbc14a3485fbf872c3a80431d789da51c876ab67014554b340cd9398caeb7752",
    "ee55d0534eaa4e1cacafea8839b5a3140cf6e8f3a20b89f7d7273f142d413129",
    "df5e67e41b1d48cd4d503b2c7c34bae085d10aa405be25bb23e59d8b743e0786",
    "50699a6c8abe3eb3a19726d001e13d73b6db61d43e374802fdca6a7f1734ea15",
    "d7e9aae966316f43acf0f74300cb3f1106074fa8b9b8aec0e44af0b3e6b7c606"]


def rows(path):
    with Path(path).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def write(path,columns,values):
    with Path(path).open("w",encoding="utf8",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(columns.split())
        for r in values:
            writer.writerow([format(v,".12g") if isinstance(v,float) else v for v in r])


def key(a,b):
    assert a.isdigit() and b.isdigit() and int(a)!=int(b)
    assert str(int(a))==a and str(int(b))==b
    return int(a),int(b)


def catalog(root,name):
    src=root/name
    assert sha256(src.read_text(encoding="utf8").encode()).hexdigest()==HASH[name]
    data=rows(src)
    a,b=("gaia_a","gaia_b") if name==ST else ("source_id_A","source_id_B")
    result={key(q[a],q[b]):q for q in data}
    assert len(result)==len(data)==(36 if name==ST else 75)
    assert len({t for pair in result for t in pair})==2*len(result)
    return result


def ordered(path,base):
    data=rows(path)
    flags={int(t["id"]):t for t in data}
    assert len(flags)==len(data)==len(base)==75
    for i,pair in enumerate(base,1):
        assert key(flags[i]["gaia_a"],flags[i]["gaia_b"])==pair
    return flags
