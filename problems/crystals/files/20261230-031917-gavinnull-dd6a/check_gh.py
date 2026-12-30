"""Control: analytic centre gradient and Hessian of Rt used by lat.box_bound versus central differences of the centre value."""
import sys
import numpy as np
import lat
if len(sys.argv) > 2:
    lat.QSTAR = float(sys.argv[2])
rng = np.random.default_rng(3)
pts = [np.array([1, 1, .5, .5, .5]), np.array([1, 1, 0, .5, .5]), np.array([1.3, 2.1, .4, .2, .35]), np.array([2.5, 5.0, -1.0, .3, .1])]
pts += [np.array([1, 1, .5, .5, .5]) + rng.uniform(-.03, .03, 5) for _ in range(3)]
for x in pts:
    x = np.round(x*2**20)/2**20
    D = np.full((1, 5), 2.0**-24)
    f = lambda y: lat.box_bound(y[None], D, verbose=True)[1]
    inf = f(x)
    g, H = inf['g'][0], inf['H'][0]
    h = 2.0**-int(sys.argv[1]) if len(sys.argv) > 1 else 2.0**-10
    gfd = np.zeros(5); Hfd = np.zeros((5, 5))
    for a in range(5):
        e = np.zeros(5); e[a] = h
        p, m = f(x + e), f(x - e)
        gfd[a] = (p['R0'][0] - m['R0'][0])/(2*h)
        Hfd[a] = (p['g'][0] - m['g'][0])/(2*h)
    print(np.round(x, 4), 'max|g-FD|=%.1e (|g|=%.2e)  max|H-FD(g)|=%.1e (|H|=%.1e)  max|H-H^T|=%.1e' %
          (np.abs(g - gfd).max(), np.abs(g).max(), np.abs(H - Hfd).max(), np.abs(H).max(), np.abs(H - H.T).max()))
