"""Fetch abstracts by DOI from OpenAlex, Europe PMC and Crossref; print them."""
import json, re, sys, time, urllib.parse, urllib.request

DOIS = {
    "KT2013": "10.1063/1.4804399",
    "KT2010": "10.1080/00268976.2010.496377",
    "KB2003": "10.1021/jp0305436",
    "BH2006": "10.1021/jp060512l",
    "Takeuchi2008": "10.1021/ci800238w",
    "FW2014": "10.1021/jp4119666",
    "Pradzynski2012": "10.1126/science.1225468",
    "Buck2014": "10.1039/c3cp55185g",
    "Moberg2019": "10.1073/pnas.1914254116",
    "Buch2004": "10.1080/01442350412331316124",
    "JM2012": "10.1021/ja210878c",
    "Lanza2023": "10.1039/d2cp05195h",
}

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "osl-verify/1.0 (mailto:noreply@example.org)"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode("utf-8"))

def openalex(doi):
    d = get("https://api.openalex.org/works/doi:" + doi)
    inv = d.get("abstract_inverted_index") or {}
    pos = {}
    for w, ps in inv.items():
        for p in ps:
            pos[p] = w
    return d.get("title"), " ".join(pos[i] for i in sorted(pos))

def epmc(doi):
    q = urllib.parse.quote('DOI:"%s"' % doi)
    d = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=%s&resultType=core&format=json" % q)
    res = d.get("resultList", {}).get("result", [])
    if not res:
        return None, ""
    r = res[0]
    return r.get("title"), re.sub(r"<[^>]+>", "", r.get("abstractText", "") or "")

def crossref(doi):
    d = get("https://api.crossref.org/works/" + urllib.parse.quote(doi))["message"]
    return (d.get("title") or [None])[0], re.sub(r"<[^>]+>", "", d.get("abstract", "") or "")

out = {}
for key, doi in DOIS.items():
    out[key] = {"doi": doi}
    for name, fn in (("openalex", openalex), ("epmc", epmc), ("crossref", crossref)):
        try:
            t, a = fn(doi)
            out[key][name] = {"title": t, "abstract": a}
        except Exception as e:
            out[key][name] = {"error": repr(e)}
        time.sleep(1.0)
json.dump(out, open(sys.argv[1], "w", encoding="utf-8"), ensure_ascii=False, indent=1)
for key, v in out.items():
    print("=====", key, v["doi"])
    for name in ("openalex", "epmc", "crossref"):
        x = v[name]
        if "error" in x:
            print(" ", name, "ERROR", x["error"])
        else:
            print(" ", name, "| title:", x["title"])
            print("    ", x["abstract"][:3000])
