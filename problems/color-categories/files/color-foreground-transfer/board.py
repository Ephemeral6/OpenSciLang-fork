"""Audit public Gibson et al. materials against the Berkeley WCS code table.
No downloads. Supply unmodified files. Pin both data content and line endings.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from decimal import Decimal
import csv
from hashlib import sha256
from math import hypot
from pathlib import Path
import re
import sys
from zipfile import ZipFile

import numpy as np
from skimage.color import deltaE_ciede2000

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT/"color-switch-counts"))
from wcs import parse_archive, POSITIONS

HASHES = {
    "chip.csv": "7b8bba51ca26256991cf98b479bc81108b9c621aedd31192e75849294adf5e3f",
    "cnum-vhcm-lab-new.txt": "82864ac378e051b6daa85e396f8e6f6d187c56d815938914b580e046dd95e3dc",
    "Munsell_WCS_codes.csv": "57e6ef354d2bc3699600b2289455146e60fce30b65b1774c2e6cf77d08d2b702",
    "foreground_background_pixels.csv": "8bb67701749c0f9abde6f117516dd77639969545262c95d1d7119112a2a28e9a",
}


def code(pos):
    return pos[0]+str(pos[1])


def split(s):
    return s[0], int(s[1:])


def source(root, name):
    p = root/name
    if sha256(p.read_bytes()).hexdigest() != HASHES[name]:
        raise ValueError(f"Unexpected {name}. Use original bytes, including line endings.")
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.reader(f, delimiter="\t" if name.endswith(".txt") else ","))[1:]


def identity(hue, value, chroma):
    n, letters = re.fullmatch(r"([0-9.]+)([A-Z]+)", hue).groups()
    return Decimal(n), letters, Decimal(value), int(chroma)


def munsell(s):
    a, b, c = re.fullmatch(r"([0-9.]+[A-Z]+)([0-9.]+)/([0-9]+)", s).groups()
    return identity(a,b,c)


@dataclass(frozen=True)
class Chip:
    key: str
    archive: str
    matched: str
    fg: int
    bg: int

    @property
    def issue(self):
        return "no_pixels" if not self.fg+self.bg else "unmatched" if not self.matched else "ok"

    @property
    def prob(self):
        if not self.fg+self.bg:
            raise ValueError("No pixels")
        return (self.fg+1)/(self.fg+self.bg+2)


def inputs(root, archive):
    with ZipFile(archive) as z:
        rows = z.read("WCS-Data-20110316/chip.txt").decode("utf-8").splitlines()
    ids = {s.split("\t")[0]:s.split("\t")[3] for s in rows}
    mit = source(root,"chip.csv")
    assert len(mit) == len(ids) == 330 and all(ids[i]==r+h==v for i,r,h,v in mit)
    lab, keys, lookup = {}, {}, defaultdict(list)
    for i,row,col,c,hue,value,L,a,b in source(root,"cnum-vhcm-lab-new.txt"):
        assert ids[i] == row+col
        if col=="0":
            continue
        lab[row+col] = tuple(map(float,(L,a,b)))
        key = identity(hue,value,c)
        keys[row+col] = key
        lookup[key].append(row+col)
    assert len(lab)==320
    mapping = {k:(munsell(label),ref) for k,label,ref in source(root,"Munsell_WCS_codes.csv")
               if k[0]!="I"}
    assert len(mapping)==160
    pixels = source(root,"foreground_background_pixels.csv")
    chips = {}
    for key, bg, fg in pixels:
        label, ref = mapping[key]
        candidates = lookup[label]
        target = candidates[0] if len(candidates)==1 else ""
        assert key not in chips and ref in lab
        chips[key] = Chip(key,ref,target,int(fg),int(bg))
    assert len(chips)==len(pixels)==80
    assert len({v.archive for v in chips.values()})==80
    matching = [v.matched for v in chips.values() if v.matched]
    assert len(matching)==len(set(matching))
    print("pixel totals F B",sum(v.fg for v in chips.values()),sum(v.bg for v in chips.values()))
    print("matches to listed WCS",sum(keys[v.archive]==mapping[k][0] for k,v in chips.items()))
    print("full-name matches",len(matching),"one column ahead",
          sum(v.matched==v.archive[0]+str(int(v.archive[1:])+1) for v in chips.values()))
    print("rows",Counter(v.issue for v in chips.values()))
    return chips,lab


def topology(chips):
    edges = []
    for r in range(8):
        row = chr(65+r)
        for c in range(1,21):
            key = row+str(c)
            assert (key in chips) == ((r+c)%2==0)
            if key not in chips:
                continue
            edges.append((key,row+str((c+1)%20+1),"H"))
            if r<7:
                for offset in (-1,1):
                    edges.append((key,chr(66+r)+str((c+offset-1)%20+1),"D"))
    assert len(edges)==len({frozenset([i,j]) for i,j,_ in edges})==220
    return edges


def stimuli(chips,lab,variant):
    if variant not in ("exact","listed","expanded"):
        raise ValueError(variant)
    subset = [v for v in chips.values() if v.issue=="ok" or
              (variant=="expanded" and v.issue=="unmatched")]
    ref = {v.key:v.matched if variant=="exact" else v.archive for v in subset}
    pairs = [(i,j,orientation) for i,j,orientation in topology(chips) if i in ref and j in ref]
    left = np.array([lab[ref[i]] for i,j,_ in pairs])
    right = np.array([lab[ref[j]] for i,j,_ in pairs])
    delta = deltaE_ciede2000(left, right)
    de76 = np.linalg.norm(left-right,axis=1)
    l1, l2 = left[:,0], right[:,0]
    c1 = np.linalg.norm(left[:,1:],axis=1)
    c2 = np.linalg.norm(right[:,1:],axis=1)
    features = np.column_stack((delta,delta**2,(l1+l2)/2,abs(l1-l2),(c1+c2)/2,abs(c1-c2)))
    additions = (left[:,1:]+right[:,1:])/2
    need = np.array([(chips[i].prob+chips[j].prob)/2 for i,j,_ in pairs])
    return pairs,ref,features,need,de76,additions


def responses(archive):
    # Arrays on the same participants at all chips, within a language only.
    for i,name,stats,table in parse_archive(archive,range(1,111),False):
        persons = sorted(set.intersection(*(set(table[q]) for q in POSITIONS)))
        if len(persons)<10:
            continue
        yield i,name,{code(q):tuple(table[q][p] for p in persons) for q in POSITIONS}
