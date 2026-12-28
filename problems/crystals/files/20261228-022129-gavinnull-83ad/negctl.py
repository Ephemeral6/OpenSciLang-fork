# Writes two negative controls from cap_K12_r1.3.json: all w times 101/100 (K raised to 13 so only F can fail),
# and K lowered to 1199/100 (mass check must fail).
import json
from fractions import Fraction as Fr

d = json.load(open("cap_K12_r1.3.json"))
a = dict(d, K="13", shells=[[r, str(Fr(w) * Fr(101, 100))] for r, w in d["shells"]])
json.dump(a, open("neg_w101.json", "w"))
json.dump(dict(d, K="1199/100"), open("neg_K1199.json", "w"))
