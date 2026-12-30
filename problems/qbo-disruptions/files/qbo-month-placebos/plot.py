"""Render the December subset of the full retrospective enumeration."""
from pathlib import Path
from importlib.util import find_spec
from functools import lru_cache
from PIL import Image, ImageDraw, ImageFont
import csv
import sys

TEXT = "#182E42"
GREY = "#486378"
FAINT = "#DBE5EB"
PALETTE = ["#E6EBEF", "#C3D6F0", "#F3C58E", "#006963"]
NAMES = ["No fit", "Fits below reference", "Ties reference", "Exceeds reference"]


def data(root, key):
    with (root/(key+".csv")).open(encoding="utf8") as f:
        return [v for v in csv.DictReader(f) if v["pool"] == "eligible"]


def colour(row):
    return int(row["zero"])+int(row["open"])+int(row["closed"])


@lru_cache(None)
def face(px, bold):
    t = Path(find_spec("matplotlib").origin).parent/"mpl-data/fonts/ttf"
    return ImageFont.truetype(str(t/("DejaVuSans"+("-Bold" if bold else "")+".ttf")), px*2)


def render(root, dst):
    im = Image.new("RGB", (2320, 1670), "white")
    d = ImageDraw.Draw(im)
    def at(*p):
        return tuple(round(x*2) for x in p)
    def word(x, y, s, sz=15, color=TEXT, strong=False, loc="lm"):
        d.text(at(x,y),s,font=face(sz,strong),fill=color,anchor=loc)
    def box(x,y,u,v,c):
        d.rectangle(at(x,y,u,v), fill=c)
    def cell(x, y, j, ref=False):
        box(x-12, y-12, x+12, y+12, PALETTE[j])
        word(x, y-1, "·+=>"[j] if not ref else "★", 18, "white" if j==3 else TEXT, True, "mm")
    ref = (2015,2019)
    rows = data(root,"december")
    whole = {r["subset"]:r for r in data(root, "summary")}
    years = sorted({int(r[k])//100 for k in ("one","two") for r in rows})
    assert len(years) == 17 and len(rows) == 136
    word(39, 40, "Many other pairs of months can be isolated", 27, TEXT, True)
    word(39, 79, "Nearby radiosondes  /  204 scorable months  /  one new monotone rule per pair  /  same eligibility throughout", 16, GREY)
    box(40,108,1120,109,FAINT)
    word(40,140,"All pairs of scorable Decembers",18,TEXT,True)
    word(40,170,"Rows give the later year. Columns give the earlier year.",14,GREY)
    X = lambda i: 112+29*i
    Y = lambda i: 212+29*i
    for j, y in enumerate(years):
        word(83,Y(j),str(y),14, TEXT, y in ref,"rm")
        if j<len(years)-1:
            word(X(j), 706, f"{y%100:02d}", 14, TEXT, y in ref,"mm")
    for r in rows:
        a, b = int(r["one"])//100, int(r["two"])//100
        cell(X(years.index(a)), Y(years.index(b)), colour(r), (a,b)==ref)
    for j,label in enumerate(NAMES+["2015 and 2019"]):
        cell(371,209+32*j,2 if j==4 else j,j==4)
        word(394,209+32*j,label,14,TEXT,j==4)
    word(638,140,"Four years apart in December",18,TEXT,True)
    word(638,170,"Only eight such pairs have coverage.",14,GREY)
    i = 0
    for r in rows:
        if r["lag"]!="48":
            continue
        a,b=int(r["one"])//100,int(r["two"])//100
        key = colour(r)
        y=210+34*i
        word(640,y,f"{a}  +  {b}",16,TEXT,(a,b)==ref)
        cell(805,y,key,(a,b)==ref)
        word(837,y,"Historical targets" if (a,b)==ref else NAMES[key],15,TEXT,(a,b)==ref)
        i+=1
    assert i == 8
    box(638,487,1118,488,FAINT)
    word(638,522,"How often can a rule fit both targets only?",17,TEXT,True)
    for i, (key,label) in enumerate([("all","All months"),("both_dec","Decembers"),("dec_neither","Other Decembers")]):
        r=whole[key]
        yes,total=int(r["zero"]),int(r["pairs"])
        y=565+49*i
        word(638,y,label,14)
        box(789,y-6,961,y+6,FAINT)
        box(789,y-6,789+172*yes/total,y+6,PALETTE[3])
        word(1117,y,f"{yes:,} / {total:,}",15,TEXT,True,"rm")
    word(638,703,"Other Decembers exclude both historical target dates.",14,GREY)
    box(40,745,1120,811,"#EEF4F7")
    word(56,766,"The reference radius is 0.16806981925 m/s in each score coordinate.",15,TEXT,True)
    word(56,792,"A fit is retrospective separation of a labelled pair. Counts do not measure forecast accuracy.",15,GREY)
    im.save(dst)


if __name__ == "__main__":
    render(Path(sys.argv[1]), Path(sys.argv[2]))
