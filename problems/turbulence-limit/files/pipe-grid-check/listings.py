"""Read the public data listings and compare with the input manifest."""
from html.parser import HTMLParser
from urllib.parse import unquote, urljoin
from urllib.request import urlopen
from pathlib import Path
import sys

from source import SITE, FILES
from profiles import write


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.names = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            href = dict(attrs).get("href", "")
            if href and not href.startswith(("?", "#")):
                self.names.append(href)


def main(raw, out):
    rows = []
    for k in ("stat_new/", "stat_2025/", "stat/", "tke_2024/",
              "stat_2025/Retau1140_FY/", "stat_2025/Retau1140_L/", "stat_2025/Retau1140_LL/"):
        path = raw/(k.strip("/").replace("/", "-")+".html")
        url = SITE+k
        if not path.exists():
            with urlopen(url, timeout=25) as response:
                content = response.read(300000)
            assert len(content) < 300000
            path.write_bytes(content)
        parser = Links()
        parser.feed(path.read_text(encoding="utf8"))
        names = {unquote(urljoin(url, v)[len(url):]) for v in parser.names
                 if urljoin(url, v).startswith(url) and urljoin(url, v) != url}
        exp = set()
        for name in FILES:
            if name.startswith(k):
                base = name[len(k):]
                exp.add(base.split("/")[0]+"/" if "/" in base else base)
        print(k, len(names), sorted(names-exp), sorted(exp-names))
        rows.append(dict(directory=k, found=len(names), expected=len(exp),
                         additional=" ".join(sorted(names-exp)), absent=" ".join(sorted(exp-names))))
    write(out/"listings.csv", rows)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
