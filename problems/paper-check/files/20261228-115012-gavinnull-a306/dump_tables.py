"""Dump all tables (label, caption, rows) from MDPI HTML or JATS XML to text."""
import sys, re
from bs4 import BeautifulSoup

def txt(e):
    return re.sub(r"\s+", " ", e.get_text(" ", strip=True))

def dump_html(path):
    soup = BeautifulSoup(open(path, encoding="utf-8", errors="replace").read(), "lxml")
    seen = set()
    for div in soup.select("div.html-table_show"):
        cap = div.select_one("div.html-caption")
        capt = txt(cap) if cap else ""
        if capt in seen:
            continue
        seen.add(capt)
        print("=" * 80)
        print("CAPTION:", capt)
        for tr in div.select("table tr"):
            print(" | ".join(txt(c) for c in tr.find_all(["td", "th"])))
        foot = div.select_one("div.html-table_foot")
        if foot:
            print("FOOT:", txt(foot))

def dump_xml(path):
    soup = BeautifulSoup(open(path, encoding="utf-8").read(), "lxml-xml")
    for tw in soup.find_all("table-wrap"):
        print("=" * 80)
        lab = tw.find("label"); cap = tw.find("caption")
        print("CAPTION:", txt(lab) if lab else "", txt(cap) if cap else "")
        for tr in tw.find_all("tr"):
            print(" | ".join(txt(c) for c in tr.find_all(["td", "th"])))
        f = tw.find("table-wrap-foot")
        if f:
            print("FOOT:", txt(f))

if __name__ == "__main__":
    p = sys.argv[1]
    (dump_xml if p.endswith(".xml") else dump_html)(p)
