"""Read only the released responses and stimulus table of Mylonas et al.
No user codes, free text or per-user results are written to disk by this module.
"""
from collections import Counter, defaultdict
import csv
import hashlib
import io
from pathlib import Path
import sys
from urllib.request import urlopen
import zipfile


URL = "https://osf.io/download/hspzx/"
SHA = "96d523f5385b1dbd8cfc6d8a2c5bd12fbb4d6e2872625dc2d272fd531246380a"
GROUPS = ("American English","British English","French","Greek","Himba")


def check(path):
    raw=path.read_bytes()
    if len(raw)!=888477 or hashlib.sha256(raw).hexdigest()!=SHA:
        raise ValueError("need SCF.zip v1 (OSF 3bqmp)")


def fetch(path):
    if not path.exists():
        with urlopen(URL,timeout=90) as h:
            data=h.read(888478)
        if hashlib.sha256(data).hexdigest()!=SHA:
            raise ValueError("release changed")
        path.write_bytes(data)
    check(path)


def save(out,name,items):
    assert items
    with (out/(name+".csv")).open("w",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=items[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)


def load(path):
    check(path)
    def rows(z,key):
        raw=z.read("SCF/data/"+key+".csv")
        return csv.DictReader(io.StringIO(raw.decode("utf-8-sig")))
    with zipfile.ZipFile(path) as z:
        chips={r["color_id"]:r for r in rows(z,"train_data_with_cam16_ucs")}
        assert len(chips)==600
        rgb={k:tuple(v[t] for t in ("R","G","B")) for k,v in chips.items()}
        assert len(set(rgb.values()))==len(chips)
        cells={l:defaultdict(lambda:defaultdict(list)) for l in GROUPS}
        total=Counter()
        for row in rows(z,"processed_combined_data"):
            l,c,j,name=(row[k] for k in ("language","color_id","user_id","color_name"))
            assert tuple(row[k] for k in ("red","green","blue"))==rgb[c]
            total[l]+=1
            if not (name.strip() and j.strip()):
                continue
            cells[l][c][j].append((name,row["response_time"]))
    assert sum(total.values())==70052
    return chips,cells,total


def valid_pair(entries):
    return (len(entries)==2 and entries[0][1].strip()!=""
            and entries[1][1].strip()!="" and entries[0][1]!=entries[1][1])


if __name__=="__main__":
    fetch(Path(sys.argv[1]))
