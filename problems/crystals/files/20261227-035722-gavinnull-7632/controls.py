#!/usr/bin/env python3
"""Negative controls for mindist.py: corrupted certificates must be rejected."""
import json, copy, sys
import mindist as m

certs = json.load(open(sys.argv[1]))['certs']
last = certs[-1]

def expect_fail(name, c):
    try:
        m.check_cert(c, verbose=False)
        print(name, ': ACCEPTED (control failed!)')
    except AssertionError as e:
        print(name, ': rejected as expected ->', str(e)[:150])

c = copy.deepcopy(last); c['beta'] = '0.7075'
expect_fail('last interval, beta raised to 0.7075', c)
c = copy.deepcopy(last); k = max(range(len(c['psi'])), key=lambda i: c['psi'][i]); c['psi'][k] //= 2
expect_fail('last interval, largest psi weight halved', c)
c = copy.deepcopy(last); c['c'] = str(m.Fr(c['c']) * m.Fr(99, 100))
expect_fail('last interval, tail constant times 0.99', c)
