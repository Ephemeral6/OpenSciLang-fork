"""Count Crossref works whose published year = created (registration) year + k.

Uses only the public Crossref REST API (https://api.crossref.org/works).
For every created year Y, query
  filter=from-created-date:Y-01-01,until-created-date:Y-12-31,
         from-pub-date:(Y+k)-01-01,until-pub-date:(Y+k)-12-31
`--counts` prints total-results per Y for offsets given; `--harvest K`
pages through all items for offset K and writes them to a JSONL file.
"""
import json, sys, time, urllib.parse, urllib.request

API = "https://api.crossref.org/works"
UA = "osl-verification-script/1.0 (OpenSciLang public-data-errors check)"
YEARS = range(1990, 2027)


def get(params):
    url = API + "?" + urllib.parse.urlencode(params)
    for attempt in range(6):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)["message"]
        except Exception as e:  # retry on transient errors
            print("retry", attempt, e, file=sys.stderr)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError(url)


def filt(y, k):
    return (f"from-created-date:{y}-01-01,until-created-date:{y}-12-31,"
            f"from-pub-date:{y + k}-01-01,until-pub-date:{y + k}-12-31")


def counts(offsets):
    out = {}
    for k in offsets:
        per = {}
        for y in YEARS:
            n = get({"filter": filt(y, k), "rows": 0})["total-results"]
            if n:
                per[y] = n
            time.sleep(0.3)
        out[k] = per
        print(k, sum(per.values()), per, flush=True)
    return out


def harvest(k, path):
    sel = ("DOI,created,issued,published,published-print,published-online,"
           "resource,publisher,prefix,member,type,container-title,deposited,"
           "indexed")
    n = 0
    with open(path, "w") as f:
        for y in YEARS:
            cursor = "*"
            while True:
                m = get({"filter": filt(y, k), "rows": 1000, "cursor": cursor,
                         "select": sel})
                items = m["items"]
                for it in items:
                    f.write(json.dumps(it) + "\n")
                n += len(items)
                if not items or len(items) < 1000:
                    break
                cursor = m["next-cursor"]
                time.sleep(0.3)
    print("harvested", n)


if __name__ == "__main__":
    if sys.argv[1] == "--counts":
        res = counts([int(x) for x in sys.argv[2].split(",")])
        json.dump(res, open(sys.argv[3], "w"), indent=1)
    else:
        harvest(int(sys.argv[2]), sys.argv[3])
