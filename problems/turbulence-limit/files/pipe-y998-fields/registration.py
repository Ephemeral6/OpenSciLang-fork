"""Compare lists of lengths, without assuming matching contents."""
from collections import Counter
import json
from pathlib import Path
import sys
from urllib.parse import urlencode
from urllib.request import urlopen
import zipfile

from moments import LABEL, save

SUFFIX = dict(zip(LABEL, ("hlc3qy", "ko64gg", "mjzuwl", "7dyvpf", "ndaslj")))
SEARCH = "https://api.datacite.org/dois?"+urlencode({
    "query":"creators.name:Yao AND titles.title:pipe AND url:dataverse.tdl.org",
    "page[size]":35})


def compare(raw, local, out):
    if not local.exists():
        with urlopen(SEARCH, timeout=60) as response:
            local.write_bytes(response.read())
    meta = json.loads(local.read_text(encoding="utf8"))
    records = {v["attributes"]["doi"].lower():v["attributes"] for v in meta["data"]}
    results = []
    for re in LABEL:
        doi = "10.18738/t8/"+SUFFIX[re]
        a = records[doi]
        archive = f"Retau_{LABEL[re]}.zip"
        with zipfile.ZipFile(raw/archive) as f:
            S = Counter(d.file_size for d in f.infolist() if not d.is_dir())
            rms = f.getinfo(f"PIPE_Re{LABEL[re]}_RMS.dat").file_size
        T = Counter(map(int, a["sizes"]))
        results.append(dict(Reb=re,doi=doi,registry_updated=a["updated"],
                            version=a["version"],archive=archive,
                            archive_entries=sum(S.values()), sizes_listed=sum(T.values()),
                            matched=sum((S&T).values()), rms_bytes=rms,
                            same_length_count=T[rms],
                            other_sizes=" ".join(str(n) for n in sorted((T-S).elements()))))
    save(out,"registered_sizes",results)


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:4]))
