"""Exact check of a certificate in the lj-weighted-centres format with any
rational scale s, any degree and any number of layers.

All inequality tests are the functions of lj-weighted-centres/check.py
(UknownPerson, CC BY 4.0), imported unchanged: geometry_checks, read_layer,
layer_poly, all_breaks, numerator, positive, evaluate.  Only its hard-coded
s = 2, nine layers and the diagnostic controls tied to the two old
certificates are dropped.  Standard library only.

usage: python wcheck.py PATH/TO/check.py CERT.json
"""
import importlib.util
import json
import sys
from fractions import Fraction as Q

spec = importlib.util.spec_from_file_location('wc_check', sys.argv[1])
ck = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ck)


def main(path):
    data = json.load(open(path, encoding='utf-8'))
    ck.geometry_checks()
    ck.controls()
    s = Q(data['s']); p = list(map(Q, data['p']))
    ck.need(s > 0 and p[-1] > 0, 'spectrum')
    layers = [ck.read_layer(row) for row in data['layers']]
    ck.need(len(layers) >= 1, 'layers')
    na, da = ck.positive(p)
    base, den, h0 = ck.numerator(s, p)
    edges = ck.all_breaks(layers)
    count = md = 0

    def g(t):
        return ck.add(*(ck.layer_poly(t, row) for row in layers))
    for lo, hi in zip(edges, edges[1:] + [None]):
        poly = g((lo + hi) / 2 if hi is not None else lo + 1)
        val = ck.evaluate(g(lo), lo)
        y = lo / s ** 2
        ck.need(ck.evaluate(base, y) + val * ck.evaluate(den, y) >= 0, 'jump endpoint')
        bonus = [z * s ** (2 * i) for i, z in enumerate(poly)]
        k, j = ck.positive(ck.add(base, ck.mul(den, bonus)), y, None if hi is None else hi / s ** 2)
        count += k; md = max(md, j)
    price = 5 * sum(layer[4] for layer in layers)
    cost = h0 / 2 + price
    print('degree, scale, layers, distance pieces:', len(p) - 1, s, len(layers), len(edges))
    print('Bernstein leaves (spectrum, space):', na, count, 'depths:', da, md)
    print('h(0)/2 <=', ck.outward(h0 / 2), 'price <=', ck.outward(price))
    print('exact cost:', cost)
    print('E/N >= -' + ck.outward(cost))
    return cost


if __name__ == '__main__':
    main(sys.argv[2])
