"""Independent pure-stdlib verification of oracle-bones/zhuan-yong-counts.
Reads problems/oracle-bones/data/corpus.json relative to the repository root.
"""
import csv
import json
from collections import Counter
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[4]
CORPUS = json.loads((ROOT / "problems/oracle-bones/data/corpus.json").read_text(encoding="utf-8"))
SRC_FILES = ROOT / "problems/oracle-bones/files/zhuan-yong-counts"

ANIMALS = set("牛牢犬廌雞彘羊豚牝豖牡豕馬")
RE_ID = re.compile(r"^\[[^\]]+\]$")

def is_uncertain(tok):
    return tok == "□" or bool(RE_ID.match(tok))

def expand_chars(toks):
    out = []
    for t in toks:
        if RE_ID.match(t):
            out.append(t)
        else:
            out.extend(list(t))
    return out

def summarize(mode, lo, hi, first_only=True, dedup=False, excl_buyong=False):
    seen = set()
    tot = anim = susp = susp_no_anim = pos = pos_no_anim = 0
    for piece, lines in CORPUS:
        for orig in lines:
            toks = orig if mode == "orig" else expand_chars(orig)
            by_i = {}
            for i, t in enumerate(toks):
                if t == "叀":
                    for j in range(i + 1, len(toks)):
                        if toks[j] == "用":
                            g = j - i - 1
                            if lo <= g <= hi:
                                by_i.setdefault(i, []).append((j, g))
            for i, js in by_i.items():
                for j, g in ([js[0]] if first_only else js):
                    if excl_buyong and j > 0 and toks[j - 1] == "不":
                        continue
                    if dedup:
                        key = (piece, tuple(orig), i, j)
                        if key in seen:
                            continue
                        seen.add(key)
                    mid = toks[i + 1:j]
                    has_a = any(ch in ANIMALS for tok in mid if not RE_ID.match(tok) for ch in tok)
                    u_cnt = sum(1 for tok in mid if is_uncertain(tok))
                    tot += 1
                    anim += int(has_a)
                    if u_cnt > 0:
                        susp += 1
                        pos += u_cnt
                        if not has_a:
                            susp_no_anim += 1
                            pos_no_anim += u_cnt
    return (tot, anim, susp, susp_no_anim, pos, pos_no_anim)

print("pieces:", len(CORPUS), "lines:", sum(len(ls) for _, ls in CORPUS))
cases = [
    ("orig 1-4", "orig", 1, 4, True, False, False),
    ("char 1-4", "char", 1, 4, True, False, False),
    ("orig 0-3", "orig", 0, 3, True, False, False),
    ("orig 1-3", "orig", 1, 3, True, False, False),
    ("orig 0-4 all", "orig", 0, 4, False, False, False),
    ("orig 1-4 dedup", "orig", 1, 4, True, True, False),
    ("orig 1-4 no-buyong", "orig", 1, 4, True, False, True),
    ("char 1-4 no-buyong", "char", 1, 4, True, False, True),
    ("orig 1-9", "orig", 1, 9, True, False, False),
]
for name, *args in cases:
    print(f"{name:20s}: {summarize(*args)}")

matches = [
    (m, fo, lo, hi)
    for m in ("orig", "char")
    for fo in (True, False)
    for lo in range(13)
    for hi in range(lo, 13)
    if summarize(m, lo, hi, fo)[:2] == (137, 44)
]
print("matches (137, 44):", matches)

with (SRC_FILES / "pairs.tsv").open(encoding="utf-8-sig") as f:
    pairs = list(csv.DictReader(f, delimiter="\t"))
with (SRC_FILES / "positions.tsv").open(encoding="utf-8-sig") as f:
    positions = list(csv.DictReader(f, delimiter="\t"))
with (SRC_FILES / "hyz.tsv").open(encoding="utf-8-sig") as f:
    hyz = list(csv.DictReader(f, delimiter="\t"))

s1 = {(r["片号"], r["片内行"], r["项位"]) for r in positions if r["无动物字的待查字位"] == "1"}
s2 = {(r["片号"], r["片内行"], r["项位"]) for r in positions if r["占位框或编号"] == "1"}
print("positions sets:", len(s1), len(s2), "overlap:", len(s1 & s2), "s1-s2:", s1 - s2, "s2-s1:", s2 - s1)
print("hyz counts:", dict(sorted(Counter(r["译文处理"] for r in hyz).items())))
assert len(pairs) == 167 and len(positions) == 39 and len(hyz) == 37
assert len(s1) == 32 and len(s2) == 32 and len(s1 & s2) == 31
