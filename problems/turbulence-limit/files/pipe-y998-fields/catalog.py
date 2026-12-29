"""Inventory of public files, using the catalog's pagination controls."""
from pathlib import Path
from urllib.request import urlopen
from urllib.parse import urlencode
import sys
import json

def list_cases(re):
    base = "https://www.kaggle.com/api/v1/datasets/"
    slug = f"datafluid/incompressible-pipe-flow-dns-reb{re}"
    with urlopen(base+"view/"+slug,timeout=60) as req:
        meta=json.load(req)
    assert meta["currentVersionNumber"]==1 and meta["licenseName"]=="Apache 2.0"
    res={k:meta[k] for k in ("currentVersionNumber","title","ref","licenseName","totalBytes","lastUpdated")}
    res["files"]=[]
    token=""
    for page in range(10):
        url=base+"list/"+slug+("?"+urlencode({"pageToken":token}) if token else "")
        with urlopen(url,timeout=60) as req:
            entry=json.load(req)
        for v in entry["datasetFiles"]:
            res["files"].append((v["name"],v["totalBytes"]))
        if not entry["hasNextPageToken"]:
            break
        if token==entry["nextPageToken"]:
            raise RuntimeError("no next page")
        token=entry["nextPageToken"]
    assert len(set(n for n,b in res["files"]))==len(res["files"])
    total=sum(b for n,b in res["files"])
    print(re,len(res["files"]),total,res["totalBytes"],flush=True)
    print([int(n[7:15]) for n,b in res["files"] if n.endswith(".h5")],flush=True)
    return res

if __name__=="__main__":
    dest=Path(sys.argv[1])
    dest.mkdir(exist_ok=True,parents=True)
    for re in (5300,19000,37700):
        data=list_cases(re)
        (dest/f"catalog{re}.json").write_text(json.dumps(data,indent=2),encoding="utf8")
