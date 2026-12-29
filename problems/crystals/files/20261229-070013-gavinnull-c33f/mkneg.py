"""Negative-control families derived from fam_0.20.json (each must be rejected by cert_local2d.py)."""
import json
from fractions import Fraction

F = json.load(open("fam_0.20.json"))
G = json.loads(json.dumps(F))
G["orbits"][0]["M"][0] = str(Fraction(G["orbits"][0]["M"][0]) + Fraction(1, 100))   # nearest-neighbour alpha + 1/100
json.dump(G, open("neg_alpha.json", "w"), indent=1)
H = json.loads(json.dumps(F))
H["delta"] = "21/100"                                                              # same minorants, larger radius
json.dump(H, open("neg_delta.json", "w"), indent=1)
