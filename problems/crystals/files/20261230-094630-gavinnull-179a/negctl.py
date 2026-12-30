"""Make perturbed copies of a certificate for negative controls.
usage: python3 negctl.py cert.json   -> neg_c2.json (c_kmin += 1/100), neg_lead.json (c_kmax -> -c_kmax)"""
import sys, json
from fractions import Fraction as Fr
d = json.load(open(sys.argv[1]))
a = dict(d); a["c"] = list(d["c"]); a["c"][0] = str(Fr(a["c"][0]) + Fr(1, 100))
json.dump(a, open("neg_c2.json", "w"))
b = dict(d); b["c"] = list(d["c"]); b["c"][-1] = str(-Fr(b["c"][-1]))
json.dump(b, open("neg_lead.json", "w"))
print("wrote neg_c2.json neg_lead.json")
