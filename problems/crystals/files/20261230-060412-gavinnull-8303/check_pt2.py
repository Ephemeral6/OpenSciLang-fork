import time
import smallgap as sg
import control as c

x = (1.2042, 1.2042, 0.0, 0.54, 0.5574)
v0, _ = c.score2(*x, (0.5, 0.5), (0.5, 0.5), RC=16.0)
print("direct -2E at the ab57 maximiser", v0)
for e in (1e-7, 1e-3, 2e-3, 4e-3, 8e-3, 1.6e-2):
    a, b, m, h, k = x
    box = ((a - e, a + e), (b - e, b + e), (0.0, 2 * e), (0.54 - 2 * e, 0.54), (k - e, k + e))
    t = time.time()
    v, parts = sg.box_bound2(box, True)
    print("half-width %.4g  bound %.5f  excess %.5f  time %.2fs" % (e, v, v - v0, time.time() - t))
