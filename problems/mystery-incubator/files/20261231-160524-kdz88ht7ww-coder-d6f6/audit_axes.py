"""Audit Matter's Scholar@UC workbook, doi:10.7945/1qbt-dm02. Python 3.11, openpyxl."""
import argparse
from hashlib import sha256
from itertools import product
from math import cos, sin, radians, sqrt, fsum, atan2, degrees, isclose
from pathlib import Path
import openpyxl

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("workbook", type=Path)
path = parser.parse_args().workbook
digest = sha256(path.read_bytes()).hexdigest()
print("SHA-256", digest)
if digest != "ad035502429ff44f4f52957c0b2ea904b695adae295d8531b72740d88b6b547c":
    raise ValueError("Unexpected workbook bytes")
w = openpyxl.load_workbook(path, read_only=True, data_only=True)
for sheet, cell in [(w.worksheets[2], "A20"), (w.worksheets[4], "K21")]:
    print(sheet.title, cell, sheet[cell].value[:29])
    assert "expected mean 0.00" in sheet[cell].value
print(w["Data"]["G1"].value)
master = {r[0]: r[4:] for r in w["Master"].values}
rows = {}
for num, key, sex, s, o, n, group, post in w["Data"].values:
    if type(num) != int:
        continue
    assert key not in rows
    assert master[key] == (s, o, n, "Winter" if group == "Cold" else group, post)
    a = tuple(None if t is None else (t + 180) % 360 - 180 for t in (s,o,n,post))
    assert all(abs(t) <= 90 for t in a if t is not None)
    if None in a[:3]:
        assert a[0] is not None and a[1:] == (None,)*3
    rows[key] = (*a, group)
w.close()
full = {k:r for k,r in rows.items() if r[2] is not None}
assert (len(rows), len(full)) == (27,23)
arms = []
for g in ("Cold","Fall"):
    assigned = {k:r for k,r in full.items() if r[4] == g}
    pairs = {k:r for k,r in assigned.items() if r[3] is not None}
    print(g, "assigned, retested", len(assigned), len(pairs))
    arms.append(pairs)
cold, fall = arms

def north(t):
    return sin(radians(t))

def u(angles, ref):
    return sqrt(2/len(angles))*fsum(cos(radians(t-ref)) for t in angles)

print("sample n printed upright north south mean_deg")
for name, sample, col, reported in [
    ("3DS",full,0,5.403), ("OWS",full,1,5.961), ("3DN",full,2,6.142),
    ("pre",cold,2,4.199), ("post",cold,3,3.291)]:
    x = [r[col] for r in sample.values()]
    up, lat, south = [u(x,b) for b in (0,90,270)]
    assert round(up,3) == reported
    assert isclose(lat, sqrt(2/len(x))*fsum(map(north,x)))
    assert isclose(south,-lat)
    reflected = [-t for t in x]
    assert u(reflected,0) == up and isclose(u(reflected,90),-lat)
    print(name,len(x),reported,*(round(t,6) for t in (up,lat,south,degrees(atan2(lat,up)))))

for name, sample, end in [("field",full,0),("cold",cold,3),("fall",fall,3)]:
    cross = [k for k,r in sample.items() if r[2]<0<r[end]]
    print(name,"strict crossings",cross)
    if name == "cold":
        print("already north at OWS",[k for k in cross if sample[k][1]>0])
        print("max absolute change",max(abs(r[3]-r[2]) for r in sample.values()))
    if end == 3:
        delta = [north(r[3])-north(r[2]) for r in sample.values()]
        observed = abs(fsum(delta))
        hits = sum(abs(fsum(a*b for a,b in zip(signs,delta))) >= observed-1e-12
                   for signs in product((-1,1),repeat=len(delta)))
        print("mean north change",fsum(delta)/len(delta),"two-sided tail",hits,2**len(delta))
