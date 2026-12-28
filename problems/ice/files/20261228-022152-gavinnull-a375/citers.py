"""List works citing KT2013, KT2010, KB2003 and Bandow-Hartke 2006 (OpenAlex), with keyword flags in title/abstract."""
import json, re, sys, time, urllib.parse, urllib.request

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "osl-verify/1.0 (mailto:noreply@example.org)"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode("utf-8"))

def abstract(w):
    inv = w.get("abstract_inverted_index") or {}
    pos = {p: k for k, ps in inv.items() for p in ps}
    return " ".join(pos[i] for i in sorted(pos))

for doi in sys.argv[1:]:
    wid = get("https://api.openalex.org/works/doi:" + doi)["id"].rsplit("/", 1)[1]
    cursor, rows = "*", []
    while cursor:
        d = get("https://api.openalex.org/works?filter=cites:%s&per-page=200&cursor=%s&mailto=noreply@example.org" % (wid, cursor))
        rows += d["results"]
        cursor = d["meta"].get("next_cursor")
        if not d["results"]:
            break
        time.sleep(1)
    print("#### cited by", doi, len(rows))
    for w in rows:
        text = (w.get("title") or "") + " " + abstract(w)
        flag = []
        if re.search(r"TIP4P", text):
            flag.append("TIP4P")
        if re.search(r"global (minim|optim)", text, re.I):
            flag.append("GM")
        nums = [int(x) for x in re.findall(r"(?:n\s*[=≤<]+\s*|\(H2O\)\s*_?)(\d{2,4})", text) if 55 < int(x) < 1000]
        if nums:
            flag.append("n>55:" + ",".join(map(str, sorted(set(nums)))))
        print(w.get("publication_year"), "|", (w.get("doi") or w["id"]).replace("https://doi.org/", ""), "|", w.get("title"), "|", " ".join(flag))
    time.sleep(1)
w = get("https://api.openalex.org/works/doi:10.1021/acs.jctc.7b00938")
print("#### jctc.7b00938:", w.get("title"), "|", abstract(w))
