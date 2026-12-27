"""Make negative-control copies of the kelvin-m-triplet checker (run from the root of a
scratch copy of the repository).  Each copy changes exactly one thing; every run must stop
with an AssertionError.  Creates problems/kelvin-foam/files/nc_* and refuses to overwrite.
Control 1: run check_m.py with --fields <path of nc_field/fields.json>."""
import json, shutil, pathlib
F = pathlib.Path("problems/kelvin-foam/files")
SRC = F / "kelvin-m-triplet"

def copy(name):
    d = F / name
    assert not d.exists(), f"{d} exists; use a fresh scratch copy"
    shutil.copytree(SRC, d)
    return d

def sub(path, old, new):
    t = path.read_text()
    assert t.count(old) == 1, old
    path.write_text(t.replace(old, new))

# 1. one integer of the +-+ trial field changed by one unit (2^-26)
d = json.loads((SRC / "fields.json").read_text())
d["+-+"][0][1][100] += 1
nf = F / "nc_field"
assert not nf.exists(), f"{nf} exists; use a fresh scratch copy"
nf.mkdir()
(nf / "fields.json").write_text(json.dumps(d))
# 2. coarse cap of the +-+ field 2.159 -> 2.158 (stored value 2.158873...)
sub(copy("nc_cap") / "check_m.py", 'LEAD: "2.159"', 'LEAD: "2.158"')
# 3. claimed upper bound of rank 13: 2.090 -> 2.0899 (stored value 2.0899320...)
sub(copy("nc_upper") / "check_m.py", '"1.965", "1.960", "2.090"', '"1.965", "1.960", "2.0899"')
# 4. claimed lower bound of the ++-/--- pair: 2.093 -> 2.0937 (stored value 2.0936223...)
sub(copy("nc_lower") / "check_m.py", '"2.098", "2.093", "2.1865"', '"2.098", "2.0937", "2.1865"')
# 5. corrupted expected count: -++ entry of the preliminary count2295 nets 1 -> 0
#    (the relaxed preliminary matrix gives an upper count of 1; this tests the bookkeeping only)
sub(copy("nc_count") / "check_m.py", '[0, 1, 1, 1, 1, 0, 0, 1]', '[0, 1, 1, 1, 0, 0, 0, 1]')
# 6. stored certificate: lower end of 'coarse +-+' moved by 1e-9
c = copy("nc_cert")
cert = json.loads((c / "certificate.json").read_text())
cert["coarse +-+"] = [cert["coarse +-+"][0] - 1, cert["coarse +-+"][1] - 1]
(c / "certificate.json").write_text(json.dumps(cert, indent=2, sort_keys=True))
print("made 6 controls")
