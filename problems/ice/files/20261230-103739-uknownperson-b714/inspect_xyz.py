"""Run from a scratch directory containing problems/ice/tools. Only repository water.py and optional mbpol.py are imported."""
import csv, hashlib, json, re, sys
from pathlib import Path
here = Path(__file__).resolve().parent
sys.path.insert(0, str(Path("problems/ice/tools").resolve()))
import water

def read(folder, name):
    with (folder / name).open(encoding="utf8") as f:
        return list(csv.DictReader(f))

def check(folder, kind, log):
    raw = (folder / (kind + ".xyz")).read_bytes()
    docs = read(folder, log)
    keys = {Path(x["xyz"]).stem if kind == "stress" else x["id"]: x for x in docs}
    dest = Path(kind)
    dest.mkdir(exist_ok=True)
    offset = 0
    for row in read(folder, kind + "_index.csv"):
        key = row["id"]
        assert re.fullmatch("[a-zA-Z0-9_]+", key)
        assert offset == int(row["start"])
        block = raw[offset:offset + int(row["length"])]
        offset += len(block)
        assert hashlib.sha256(block).hexdigest() == row["sha256"]
        p = dest / (key + ".xyz")
        if p.exists():
            assert p.read_bytes().replace(b"\r\n", b"\n") == block
        else:
            with p.open("xb") as stream:
                stream.write(block)
        [(_, mols)] = list(water.read(p))
        line = keys.pop(key)
        core = len(water.ice(mols)[1])
        assert ("largest group %d " % core) in line["log"]
        ref = float(line["new" if kind == "stress" else "energy"])
        assert abs(float(re.search(r" E = ([-.0-9]+)", line["log"])[1]) - ref) < .0002
        if "--mbx" in sys.argv:
            import mbpol
            system = mbpol.System(mols)
            try:
                energy, grad = system.gradient(mbpol.flat(mols))
                assert abs(energy - ref) < .0002
            finally:
                system.close()
    assert not keys and offset == len(raw)
    print(kind, len(docs), "matched")

if __name__ == "__main__":
    check(here, "xyz", "test_labels.csv")
    check(here, "stress", "stress_labels.csv")
    if len(sys.argv)>1 and sys.argv[1]!="--mbx":
        other = Path(sys.argv[1])
        for kind in ("relaxed", "tight"):
            check(other, kind, kind+"_labels.csv")
        data = read(other, "transitions.csv")
        pred = {r["id"]:r for r in read(here, "test_labels.csv")}
        for group in sorted(set(r["size"] for r in data)):
            members = [r for r in data if r["size"] == group]
            for t in [10, 12, 13]:
                minima = [min(float(r["energy"]) for r in members if (int(r["end"])>=t)==v) for v in (0,1)]
                print(group, t, minima[1]-minima[0])
        for r in data:
            assert ("largest group "+r["start"]+" ") in pred[r["id"]]["log"]
            assert len(water.ice(next(water.read(Path("relaxed",r["id"]+".xyz")))[1])[1]) == int(r["end"])
