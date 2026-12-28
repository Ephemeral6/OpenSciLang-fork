"""Float diagnostics only: apply the per-orbit shrink eta of fam_D.json to the SDP output symF_D.json
and write symS_D.json (input of check_float.py).  Usage: python3 shrink.py 0.085"""
import json, sys

def c3(b): m1, m2, k = b; return (-m1 - m2 - k % 2, m1, k)
def sh(b): m1, m2, k = b; return (m1, m2, -k)
def sv(b): m1, m2, k = b; return (m2, m1, k)
def neg(b): return (-b[0], -b[1], -b[2])

def orbit(b):
    gens = (c3, sh, sv) + ((neg,) if b[2] % 2 == 0 else ())
    seen = {b}; fr = [b]
    while fr:
        nf = []
        for x in fr:
            for g in gens:
                y = g(x)
                if y not in seen:
                    seen.add(y); nf.append(y)
        fr = nf
    return seen

D = sys.argv[1]
d = json.load(open('symF_%s.json' % D)); f = json.load(open('fam_%s.json' % D))
eta = {}
for o in f['orbits']:
    for b in orbit(tuple(o['rep'])):
        eta[b] = float(o['eta'])
for b in d['bonds']:
    e = eta[tuple(b['idx'])]
    b['M'] = [b['M'][0] - e, b['M'][1] - e, b['M'][2] - e] + b['M'][3:]
json.dump(d, open('symS_%s.json' % D, 'w'))
print('ok', len(d['bonds']))
