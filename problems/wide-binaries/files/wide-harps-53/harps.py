"""Align the HARPS pilot data to the later IDs and verify numeric chain members."""
from pathlib import Path
from hashlib import sha256
import io
import math
import sys
import zipfile
import zlib
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"wide-thermal-36"))
from orbit_data import system,rows,write,MEMBERS

RAW="gaia_purewb_3D_valueadded_harpscorr_perspective.csv"
CHECK="96858de349a841ccf0e3035455a443bb7c4ee815438e4ce408057ff23ac327dd"
EARLY=(1,3,5,6,9,12,24,31)


def original(root):
    file=root/RAW
    assert sha256(file.read_bytes()).hexdigest()==CHECK
    table=rows(file)
    assert len(table)==len({(t["source_id1"],t["source_id2"]) for t in table})==32
    assert len({t[f"source_id{j}"] for t in table for j in (1,2)})==64
    return table


def as_binary(i,t):
    r={}
    for j,x in enumerate(("A","B"),1):
        for k,unit in [("RA","deg"),("DEC","deg"),("M","Msun"),("d","pc"),("RV","km/s")]:
            r[f"{k}_{x}[{unit}]"]=t[f"{k}{j}[{unit}]"]
        r[f"d_{x}_err[pc]"]=t[f"d{j}_err[pc]"]
        for tail in ("ra","dec"):
            for add in ("","_err"):
                key=f"pm{tail}_{x}{add}[mas/yr]"
                if key=="pmdec_B_err[mas/yr]":
                    key="mudec_B_err[mas/yr]"
                r[key]=t[f"mu{j}{tail}{add}[mas/yr]"]
    r["vr[km/s]"]=t["vr[km/s]"]
    # The pilot launcher explicitly uses both component RV errors and .04 km/s.
    r["vr_err[km/s]"]=math.hypot(float(t["RV1_err[km/s]"]),float(t["RV2_err[km/s]"]),.04)
    return system(i,r)


def overlap(root):
    pilot=original(root)
    recent=rows(MEMBERS/"membership.csv")
    pairs={(t["gaia_a"],t["gaia_b"]):int(t["id"]) for t in recent}
    result={}
    for j,t in enumerate(pilot,1):
        ab=t["source_id1"],t["source_id2"]
        assert ab[::-1] not in pairs
        if ab in pairs:
            i=pairs[ab]
            result[i]=(j,t,as_binary(i,t))
    assert sorted(result)==list(range(53,61))
    assert tuple(result[k][0] for k in sorted(result))==EARLY
    return result


def sample(root,i,field="Gam"):
    q=next(a for a in rows(HERE/"members.csv") if a["file"]==f"{i}_{field}.npy")
    src=root/q["file"]
    if src.is_file():
        raw=src.read_bytes()
    else:
        # Restrict to the named numeric member. No filesystem extraction.
        with zipfile.ZipFile(root/"HARPS.zip") as z:
            info=z.getinfo(q["member"])
            assert info.file_size==int(q["bytes"]) and info.header_offset==int(q["start"])
            raw=z.read(info)
    assert len(raw)==int(q["bytes"])
    assert f"{zlib.crc32(raw):08x}"==q["crc32"]
    assert sha256(raw).hexdigest()==q["sha256"]
    v=np.load(io.BytesIO(raw),allow_pickle=False)
    assert v.shape==(2000000,) and v.dtype==np.float64 and np.all(np.isfinite(v))
    return v


if __name__=="__main__":
    folder=Path(sys.argv[1])
    d=overlap(folder)
    for q in rows(HERE/"members.csv"):
        idx,label=q["file"][:-4].split("_")
        m=int(idx)
        assert q["member"]==f"HARPS/{label}_{d[m][1]['source_id1']}_HARPS_general_run2.npy"
        v=sample(folder,m,label)
        print(q["file"],len(v),np.median(v))
