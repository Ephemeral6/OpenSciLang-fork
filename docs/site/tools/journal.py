"""Build the Pages site and an offline edition from the same public records."""

import argparse
import base64
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SITE = ROOT / "docs/site"
SOURCE = SITE / "journal"
sys.path.insert(0, str(ROOT / "tools"))
import lib  # noqa: E402


def read(path):
    return path.read_text(encoding="utf-8")


def dump(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def records(root):
    """Use the same IDs, translations, statuses and visibility rules as the repository."""
    w = lib.world(root)
    if w.bad or w.twice:
        raise ValueError("Invalid or duplicate records")
    for x in sorted(w.entries.values(), key=lambda item: (item.at, item.id)):
        if x.gone or x.notice or lib.archived(x.problem) or not w.listed(x.problem):
            continue
        text = read(root / x.path)
        translation = root / f"problems/{x.problem}/translations/{x.id}.zh.md"
        if translation.is_file():
            text = read(translation)
        body = re.sub(r"\A---\n.*?\n---\n", "", text, flags=re.S)
        body = re.sub(r"<!--.*?-->", "", body, flags=re.S).strip()
        yield dict(
            id=x.id, problem=x.problem, title=x.name(), at=x.at, by=x.get("by"),
            by_id=x.by_id, ai=x.get("ai"), status=w.status(x.id),
            up=x.get("from") or None, uses=x.list("uses"), about=x.get("about") or None,
            result=x.get("result") or None, scope=x.get("redid"),
            files=[name for name, _ in lib.attached(x, root) if not name.endswith(".hidden")],
            body=re.sub(r"^# .+\n?", "", body).strip(),
        )


def ice_data():
    """Read the six ice-bearing MB-pol clusters. Never run attachment programs."""
    folder = ROOT / "problems/ice"
    table = read(folder / "translations/ice-baseline.zh.md")
    xyz, energy = {}, {}
    for line in table.splitlines():
        if re.match(r"^\| \d+ \|", line):
            parts = line.strip("|").split("|")
            energy[int(parts[0])] = [float(v.replace("−", "-")) for v in parts[1:5]]
    for n in (90, 123, 150, 175, 200, 293):
        path = folder / f"files/ice-baseline/mb-pol-n{n}-ice.xyz"
        atoms = [s.split() for s in read(path).splitlines()[2:]]
        if len(atoms) != n * 3 or any(len(a) != 4 or a[0] != "OHH"[i % 3] for i, a in enumerate(atoms)):
            raise ValueError(f"Unexpected atom list in {path.name}")
        xyz[n] = [[round(float(v), 5) for v in atom[1:]] for atom in atoms]
    if xyz.keys() != energy.keys() or any(len(row) != 4 for row in energy.values()):
        raise ValueError("Missing ice data")
    return xyz, energy


def examples():
    corpus = json.loads(read(ROOT / "problems/oracle-bones/data/corpus.json"))
    for piece, rows in corpus:
        for line, row in enumerate(rows, 1):
            for i, ch in enumerate(row):
                if ch == "叀":
                    for j in range(i + 2, min(len(row), i + 6)):
                        if row[j] == "用":
                            gap = row[i+1:j]
                            yield [piece, line, gap, any(v == "□" or v.startswith("[") for v in gap)]
                            break


def uri(data, mime):
    return "data:" + mime + ";base64," + base64.b64encode(data).decode("ascii")


def portable(html, css, js, data, images):
    """The embedded JSON is inert, including when an entry contains a closing script tag."""
    data = dict(data, art={k: uri(v, "image/webp") for k, v in images.items()},
                license=uri((ROOT / "LICENSE").read_bytes(), "text/plain"),
                notice=uri((ROOT / "NOTICE").read_bytes(), "text/plain"))
    payload = dump(data).replace("<", r"\u003c")
    if "</script" in js.lower() or "</style" in css.lower():
        raise ValueError("Embedded code contains an HTML end tag")
    digest = base64.b64encode(hashlib.sha256(js.encode()).digest()).decode("ascii")
    html = html.replace("script-src 'self'", f"script-src 'sha256-{digest}'")
    html = html.replace('<link rel="stylesheet" href="journal.css">', f"<style>{css}</style>")
    html = html.replace('<script defer src="journal.js"></script>', "")
    return html.replace("</body>", '<script type="application/json" id="edition">' + payload
                        + "</script>\n<script>" + js + "</script>\n</body>")


def build(out):
    lib.use("zh")
    sha = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    items = list(records(ROOT))
    xyz, energy = ice_data()
    data = dict(sha=sha, guide=read(ROOT / "docs/start.zh.md"), records=items,
                xyz=xyz, energy=energy, examples=list(examples()))
    images = {p.stem: p.read_bytes() for p in (SITE / "art/photo").glob("*.webp")}
    html, css, js = [read(SOURCE / name) for name in ("index.html", "journal.css", "journal.js")]
    site = out / "site"
    # Each build uses a new output directory, so previously hidden records cannot linger.
    if site.exists() and any(site.iterdir()):
        raise ValueError("Use an empty output directory for a new build")
    (site / "art").mkdir(parents=True)
    (site / "records").mkdir()
    for name, content in images.items():
        (site / f"art/{name}.webp").write_bytes(content)
    edition = portable(html, css, js, data, images)
    (out / "OpenSciLang-Journal.html").write_text(edition, encoding="utf-8")
    # The web edition loads only the requested bodies, keeping the first page small.
    for r in items:
        doc = {key: r.pop(key) for key in ("body", "scope", "files")}
        (site / "records" / f"r-{r['id']}.json").write_text(dump(doc), encoding="utf-8")
    data["covers"] = sorted(images)
    for name, text in (("index.html", html), ("journal.css", css), ("journal.js", js),
                       ("research.json", dump(data))):
        (site / name).write_text(text, encoding="utf-8")
    print(f"{sha[:10]}  {len(items)} records  {site}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=ROOT / ".cache/journal")
    build(parser.parse_args().output)
