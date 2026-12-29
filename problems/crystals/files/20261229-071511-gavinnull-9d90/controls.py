"""Controls for prove.py.
positive: the 627b certificate cap_K10_r1.044.json rewritten in prove.py format (no ramps, D = tau)
negative: c140 with K0 lowered below its envelope mass; s1019 with all weights multiplied by 1.05
usage: python controls.py 627b/cap_K10_r1.044.json c140.cert.json s1019.json  (writes ctl_*.json)
"""
import sys, json
from fractions import Fraction as Fr
a = json.load(open(sys.argv[1]))
assert a['lam'] == '1'
json.dump(dict(R=a['R'], D=a['tau'], K0=a['K'], env=[['0', a['cap_radius'], '1']],
               radii=[r for r, w in a['shells']], weights=[w for r, w in a['shells']],
               ramp_ends=[], ramp_coef=[], ramp_h=[]), open('ctl_627b.json', 'w'))
c = json.load(open(sys.argv[2])); c['K0'] = str(Fr(119, 10)); json.dump(c, open('ctl_lowK.json', 'w'))
s = json.load(open(sys.argv[3])); m = Fr(105, 100)
for key in ('weights', 'ramp_coef'): s[key] = [str(Fr(x)*m) for x in s[key]]
s['D'] = str(Fr(s['D'])*m); json.dump(s, open('ctl_big.json', 'w'))
print('wrote ctl_627b.json ctl_lowK.json ctl_big.json')