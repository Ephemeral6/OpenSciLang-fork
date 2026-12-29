"""Evaluate the announced point forecasts after the six months become available.
Use raw signed tenths of m/s for Singapore at 50 hPa, January-June 2027.
Example syntax with no values: python settle.py results.json JAN FEB MAR APR MAY JUN
This script never downloads data and has no effect on published results.
"""
from pathlib import Path
import argparse
import json
from statistics import mean


def outcomes(w):
    assert len(w)==6
    increment=[v-min(w[:i+1]) for i,v in enumerate(w)]
    return {"average_recovery":mean(increment),"maximum_recovery":max(increment),"mean":mean(w)}


def settle(file,values):
    y=outcomes([v/10.0 for v in values])
    predictions=json.loads(file.read_bytes())["future"]
    scores={}
    for k,v in predictions.items():
        target="mean" if k.startswith("P4") else "maximum_recovery" if k.startswith("P2") else "average_recovery"
        scores.setdefault(target,{})[k]=abs(v-y[target])
    return dict(observed=y,absolute_errors=scores)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("file",type=Path)
    p.add_argument("values",type=int,nargs=6)
    opt=p.parse_args()
    if any(abs(z)>1500 for z in opt.values):
        p.error("Check units or missing-value codes. Do not settle a missing outcome.")
    print(json.dumps(settle(opt.file,opt.values),indent=1))
