"""Sanity check of the verifier's own interpolation argument (not the record's code).

Claim A (averaging identity): for ANY function h on the lattice Z^3, any points x_i in R^3
and grid spacing d,
    int_{[0,1)^3} sum_ij c_i c_j h(k_i(t)-k_j(t)) dt = sum_ij c_i c_j G(x_i-x_j),
with k_i(t)=floor(x_i/d+t) and G(z)=sum_m h(m) L(z/d-m), L(v)=prod max(0,1-|v_l|).
The left side is computed in floating point by enumerating all boxes of [0,1)^3 on
which every k_i(t) is constant (no sampling).  If h is positive definite on Z^3 the left side is >= 0,
hence G is positive definite and G(0)=h(0).
Negative control: replace L by a Gaussian weight; the identity must then fail.
"""
import itertools, math, random
import numpy as np

rng = random.Random(1)
nrng = np.random.default_rng(1)


def tent(v):
    return np.prod(np.maximum(0.0, 1.0 - np.abs(v)))


def gauss(v):
    return math.exp(-float(np.dot(v, v)))


def G(z, d, h, weight):
    base = np.floor(z / d).astype(int)
    tot = 0.0
    # for the tent only the 8 surrounding lattice points matter; for the control use a wider window
    rngs = [range(b - 2, b + 4) for b in base]
    for m in itertools.product(*rngs):
        m = np.array(m)
        tot += h(tuple(m)) * weight(z / d - m)
    return tot


def lhs_exact(xs, cs, d, h):
    a = xs / d
    # breakpoints in each coordinate: t where a_il + t crosses an integer
    cuts = []
    for l in range(3):
        b = sorted(set([0.0, 1.0] + [(-a[i, l]) % 1.0 for i in range(len(xs))]))
        cuts.append(b)
    tot = 0.0
    for i0 in range(len(cuts[0]) - 1):
        for i1 in range(len(cuts[1]) - 1):
            for i2 in range(len(cuts[2]) - 1):
                lo = [cuts[0][i0], cuts[1][i1], cuts[2][i2]]
                hi = [cuts[0][i0 + 1], cuts[1][i1 + 1], cuts[2][i2 + 1]]
                vol = np.prod(np.array(hi) - np.array(lo))
                if vol <= 0:
                    continue
                mid = (np.array(lo) + np.array(hi)) / 2
                k = np.floor(a + mid).astype(int)
                s = 0.0
                for i in range(len(xs)):
                    for j in range(len(xs)):
                        s += cs[i] * cs[j] * h(tuple(k[i] - k[j]))
                tot += vol * s
    return tot


def run(trials=20):
    worst_tent, worst_gauss = 0.0, 0.0
    for _ in range(trials):
        table = {}

        def h(m):  # arbitrary (non-PD, non-even) lattice function
            if m not in table:
                table[m] = nrng.normal()
            return table[m]

        n = rng.randint(2, 5)
        d = rng.uniform(0.2, 1.0)
        xs = nrng.uniform(-2, 2, size=(n, 3))
        cs = nrng.normal(size=n)
        L = lhs_exact(xs, cs, d, h)
        Rt = sum(cs[i] * cs[j] * G(xs[i] - xs[j], d, h, tent) for i in range(n) for j in range(n))
        Rg = sum(cs[i] * cs[j] * G(xs[i] - xs[j], d, h, gauss) for i in range(n) for j in range(n))
        worst_tent = max(worst_tent, abs(L - Rt))
        worst_gauss = max(worst_gauss, abs(L - Rg))
    print(f"identity with tent weights: max |LHS-RHS| over {trials} trials = {worst_tent:.3e}")
    print(f"negative control (Gaussian weights): max |LHS-RHS| = {worst_gauss:.3e}")

    # rescaling identity u^12 * Env(theta, s r) = V(r)
    worst, worst_rel = 0.0, 0.0
    for _ in range(1000):
        th = rng.uniform(1e-4, 0.5)
        r = rng.uniform(0.3, 5.0)
        u = (1 + th) / (1 - th)
        s = u / (1 - th)
        env = ((1 - th) * s * r) ** -12 - 2 * ((1 + th) * s * r) ** -6
        V = r ** -12 - 2 * r ** -6
        worst = max(worst, abs(u ** 12 * env - V) / max(1.0, abs(V)))
        worst_rel = max(worst_rel, abs(u ** 12 * env - V) / abs(V))
    print(f"rescaling identity: max |u^12*Env - V| / max(1, |V|) over 1000 samples = {worst:.3e}")
    print(f"rescaling identity: max |u^12*Env - V| / |V| over 1000 samples = {worst_rel:.3e}")
    # negative control: spatial factor s = u instead of u/(1-theta)
    th, r = 0.1, 1.2
    u = (1 + th) / (1 - th)
    env = ((1 - th) * u * r) ** -12 - 2 * ((1 + th) * u * r) ** -6
    print(f"negative control s=u (theta=0.1, r=1.2): u^12*Env = {u ** 12 * env:.6f}, V = {r ** -12 - 2 * r ** -6:.6f}")
    for n in [1, 10, 100, 1000]:
        th = 1 / (2 * (n + 1))
        print(f"theta=1/(2({n}+1)): u^12 = {((1 + th) / (1 - th)) ** 12:.6f}")


if __name__ == "__main__":
    run()
