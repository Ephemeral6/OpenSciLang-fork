"""Harvest all Crossref works with from-pub-date:2028-01-01 and tabulate
offset = published year - created year, with same-month-day and
Janeway-style URL (/article/id/<n>/) counts per offset."""
import collections as C, json, re, sys, time, urllib.parse, urllib.request

API = "https://api.crossref.org/works"
UA = "osl-verification-script/1.0 (OpenSciLang public-data-errors check)"


def get(params):
    url = API + "?" + urllib.parse.urlencode(params)
    for a in range(6):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)["message"]
        except Exception as e:
            print("retry", a, e, file=sys.stderr)
            time.sleep(5 * (a + 1))
    raise RuntimeError(url)


items, cursor = [], "*"
sel = "DOI,member,publisher,created,deposited,published,issued,resource,type"
while True:
    m = get({"filter": "from-pub-date:2028-01-01", "rows": 1000,
             "cursor": cursor, "select": sel})
    items += m["items"]
    if len(m["items"]) < 1000:
        break
    cursor = m["next-cursor"]
    time.sleep(0.5)
print("total-results", m["total-results"], "harvested", len(items),
      "unique", len({i["DOI"].lower() for i in items}))
json.dump(items, open("future.json", "w"))

J = re.compile(r"/article/id/\d+/?$")
by = C.defaultdict(list)
for it in items:
    p = it["published"]["date-parts"][0]
    c = it["created"]["date-parts"][0]
    by[p[0] - c[0]].append((it, p, c))
print("offset distribution (top 12):",
      sorted(((k, len(v)) for k, v in by.items()), key=lambda x: -x[1])[:12])
for k in (1, 2, 3, 9, 10, 11, 90, 100):
    v = by.get(k, [])
    md = sum(1 for it, p, c in v if len(p) == 3 and p[1:] == c[1:3])
    jw = sum(1 for it, p, c in v if J.search(it.get("resource", {}).get("primary", {}).get("URL", "")))
    print(f"offset {k}: n={len(v)} sameMD={md} janeway={jw}")
v10 = by[10]
dep = sum(1 for it, p, c in v10 if it["deposited"]["date-parts"][0][:3] == c[:3])
print("offset10 deposited==created (date):", dep)
jw10 = [(it, p, c) for it, p, c in v10 if J.search(it["resource"]["primary"]["URL"])]
print("offset10 janeway members:", len({it["member"] for it, p, c in jw10}))
late = [(it, p, c) for it, p, c in v10 if (c[0], c[1]) >= (2022, 7)]
print("offset10 created>=2022-07:", len(late), "of which janeway",
      sum(1 for it, p, c in late if J.search(it["resource"]["primary"]["URL"])))
print("offset10 by created year:", sorted(C.Counter(c[0] for it, p, c in v10).items()))
print("offset10 2026 by month:", sorted(C.Counter(c[1] for it, p, c in v10 if c[0] == 2026).items()))
print("janeway top publishers:", C.Counter(it["publisher"] for it, p, c in jw10).most_common(5))
with open("offset10_dois.txt", "w") as f:
    f.write("\n".join(sorted(it["DOI"].lower() for it, p, c in v10)) + "\n")
