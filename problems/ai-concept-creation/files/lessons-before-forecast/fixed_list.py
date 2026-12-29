"""Human-readable long commitments, one row per author and UTC quarter-hour."""
import csv,hashlib,json,sys
from pathlib import Path
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
from build import stamp,LIVE

def export():
    units={"Z1":("nT","nT^2"),"Z2":("nPa","nT"),"Z3":("nT","nPa"),
           "Z4":("nT","nT^2"),"Z5":("nT","nT^2"),"Z6":("nT","nPa")}
    info=json.loads(Path("fixed-check.json").read_bytes())
    rows=[]
    for z,pair in units.items():
        path=Path(z+"_fixed.csv")
        assert hashlib.sha256(path.read_bytes()).hexdigest()==info[z]["sha256"]
        with path.open(encoding="ascii",newline="") as f:
            values=list(csv.DictReader(f))
        assert len(values)==20
        for i,v in enumerate(values):
            start=LIVE+15*i
            rows.append([stamp(start),stamp(start+14),z,v["q"],pair[0],v["r"],pair[1]])
    with open("fixed-points.csv","w",encoding="ascii",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["first_minute_UTC","last_minute_UTC","author","q","unit_q","r","unit_r"])
        w.writerows(sorted(rows))
    print(len(rows),"pairs")

if __name__=="__main__":export()
