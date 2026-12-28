# Remaining full-thermal numbers, using the Model class of cut.py.
# Usage: python extras.py
from multiprocessing import Pool
import mpmath as mp
from cut import Model, bisect


def job(name):
    out = []
    if name == "eps":
        m = Model(-1, 1)
        x = mp.mpf("0.1")
        out.append(("eps(g=-1,x=0.1) = dD/D0", m.dD(x) / m.D0))
        out.append(("T1(0)-T1(0.1), g=-1", m.N0 / m.D0 - m.T(x)))
        out.append(("T1(0) g=-1", m.N0 / m.D0))
        out.append(("T1(0.5) g=-1", m.T(mp.mpf("0.5"))))
    elif name == "056":
        m = Model(-0.5, 1.2 ** 2)
        for x in ("0.5599", "0.56", "0.5601"):
            out.append(("T_{1.44}(%s) g=-0.5" % x, m.T(mp.mpf(x))))
        m = Model(-2, 1.2 ** 2)
        out.append(("T_{1.44}(0.5599) g=-2", m.T(mp.mpf("0.5599"))))
    elif name == "median0":
        # median of u at x = 0, gamma = -0.5: T_d(0) = 1/2, u = sqrt(d)
        def F(d):
            m = Model(-0.5, d, dps=25)
            return m.N0 / m.D0 - mp.mpf(1) / 2
        d = mp.findroot(F, (mp.mpf("0.30"), mp.mpf("0.34")), solver="secant", tol=1e-22)
        out.append(("median u at x=0, g=-0.5", mp.sqrt(d)))
    elif name == "medianmax":
        # max over x of the median: T_d(x)=1/2 and f_d(x)=T_d(x)=1/2
        def xstar(d):
            m = Model(-0.5, d, dps=25)
            # first upward crossing of f_d(x) = 1/2 on a coarse grid, then bisection
            grid = [mp.mpf(i) / 100 for i in range(1, 100) if mp.mpf(i) / 100 < 2 - d]
            j = next(i for i, x in enumerate(grid) if m.f(x) > mp.mpf(1) / 2)
            xs = bisect(lambda x: m.f(x) - mp.mpf(1) / 2, grid[j - 1], grid[j], mp.mpf("1e-18"))
            return m, xs
        def F(d):
            m, xs = xstar(d)
            return m.T(xs) - mp.mpf(1) / 2
        d = mp.findroot(F, (mp.mpf("0.32"), mp.mpf("0.33")), solver="secant", tol=1e-20)
        m, xs = xstar(d)
        out.append(("max median u, g=-0.5", mp.sqrt(d)))
        out.append(("  at x", xs))
        out.append(("  check T_d(x)", m.T(xs)))
    elif name == "step":
        # gamma=-1, full thermal; h=1 for a in [0.25,1], 0.001 for a in (1,1000], 0 beyond.
        # at fixed s, g = s/a; cumulative N(x)=N0-dN(x), D(x)=D0-dD(x) (integrals over g in [x,2])
        m = Model(-1, 1)
        N = lambda x: m.N0 - m.dN(x)
        D = lambda x: m.D0 - m.dD(x)
        h2 = mp.mpf("0.001")
        # s = 1: a in [0.25,1] -> g in [1,4]∩(0,2] ; a in (1,1000] -> g in [0.001,1)
        num1 = h2 * (N(h2) - N(1)) + N(1)
        den1 = h2 * (D(h2) - D(1)) + D(1)
        # s = 2: a in [0.25,1] -> g in [2,8] (empty) ; a in (1,1000] -> g in [0.002,2)
        T2 = N(2 * h2) / D(2 * h2)
        out.append(("step: T at s=1", num1 / den1))
        out.append(("step: T at s=2", T2))
        out.append(("step: ratio", T2 / (num1 / den1)))
        out.append(("step: N(1) (should be 0)", N(1)))
    elif name.startswith("grid"):
        gam, thr = {"grid1": (-0.5, 1), "grid2": (-1, 1), "grid3": (-0.5, 1.2), "grid4": (-1, 1.2)}[name]
        m = Model(gam, thr * thr, dps=20)
        top = 2 - m.d
        xs = [top * mp.mpf(10) ** (-6 + 6 * mp.mpf(i) / 150) for i in range(150)]
        sg = [mp.sign(m.f(x) - m.T(x)) for x in xs]
        flips = sum(1 for i in range(len(sg) - 1) if sg[i] != sg[i + 1])
        out.append(("%s g=%s thr=%s: sign changes of f-T on 150-pt log grid (x from 1e-6*(2-d) to (2-d))" % (name, gam, thr), flips))
    return name, out


if __name__ == "__main__":
    names = ["eps", "056", "median0", "medianmax", "step", "grid1", "grid2", "grid3", "grid4"]
    with Pool(8) as p:
        res = p.map(job, names)
    for name, out in res:
        for k, v in out:
            print(k, mp.nstr(v, 12) if not isinstance(v, int) else v)
