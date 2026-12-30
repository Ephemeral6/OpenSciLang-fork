"""Local refinement of MB on the face m = 0, h = 0.54, a = b (where all DE runs ended), over (a, h').
Numerics only.  Usage: python refine.py"""
import numpy as np
from scipy.optimize import minimize
from msup import evaluate, feasible

for G in ([1.20384784, 1.20384784, 0.0, 0.54, 0.5572],
          [1.2038481, 1.2038481, 0.0001785, 0.54, 0.5572017]):
    print('point %s  feasible %s  MB = %.7f' % (G, feasible(G), evaluate(G)[1]))


def f(v):
    G = [v[0], v[0], 0.0, 0.54, v[1]]
    return -evaluate(G)[1] if feasible(G) else 40.0


def run(x0):
    r = minimize(f, x0, method='Nelder-Mead', options={'xatol': 1e-8, 'fatol': 1e-10, 'maxfev': 300})
    return x0, r


from multiprocessing import Pool
with Pool(3) as P:
    res = P.map(run, ([1.20385, 0.5572], [1.2, 0.555], [1.21, 0.56]))
for x0, r in res:
    a, hp = r.x
    print('start %s -> MB = %.7f at a = b = %.7f, m = 0, h = 0.54, h\' = %.7f, H^2 - b = %.3e'
          % (x0, -r.fun, a, hp, (0.54 + hp) ** 2 - a))
