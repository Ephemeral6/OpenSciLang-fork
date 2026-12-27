"""Independent 3D negative-energy feasibility check for Gaia wide-binary pairs.

Model (as stated in the record wide-dr4-energy, re-derived here):
  per star the 3x3 covariance of (parallax, pmra*, pmdec) from errors and correlations;
  joint cost sum_i h_i^T Sigma_i^-1 h_i + f_i^2 <= R^2 (f_i = G-flux change in flux-error units);
  g_i = G_i + 5 log10(p_i/100) - 2.5 log10(1 + f_i/F_i),  M = sum 10^P(g_i) (Chevalier+ table 4);
  r = |d2 x2 - d1 x1| (d_i = A/p_i au), radial-velocity difference free, |mean RV| <= V;
  feasible iff some admissible state has r v^2 / (2 B M) < lambda.

Float search proposes either a witness or "infeasible". Every decision is then checked with
mpmath interval arithmetic (mpmath.iv), independent of Arb/python-flint:
  witness: direct 3D evaluation of cost, separation and relative velocity at the exact point;
  exclusion: branch and bound over the two parallax coordinates covering the whole ellipsoid,
  with a support-function bound for the proper-motion and RV freedom and a flux split.
Usage (as run for the record; out files are JSON lines, resumable):
  python solve.py input.tsv float.jsonl --workers 16 --float              # float search only
  python solve.py input.tsv cert.jsonl --v2 --workers 16 --certify float.jsonl --maxbox 60000
  python solve.py input.tsv ctl.out --v2 --controls --only e,a --rows 19,445339,1765948,1560981,923494,1023834
The reported exclusions use the --v2 bound (box_bound2). box_bound (v1) and --deep were development
paths; v1 left 4 marginal items undecided. GavinNull with Claude Opus 5.5, CC BY 4.0.
"""
import csv, json, math, sys, time
from fractions import Fraction
from multiprocessing import Pool

import numpy as np
from mpmath import iv, mpf

R2, LAM, VMAX = 25, Fraction(11, 10), 50
KF = 149597870700 / 31557600000
AF = 648000000 / math.pi
BF = 132712440018000 / 149597870700
PC = [3.129, -1.5406, 0.27513, -0.021661, 0.0005991]
PCS = ["3.129", "-1.5406", "0.27513", "-0.021661", "0.0005991"]
AST = ["ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error",
       "parallax_pmra_corr", "parallax_pmdec_corr", "pmra_pmdec_corr", "scale", "G", "F"]
TH = np.linspace(0, 2 * np.pi, 720, endpoint=False)

# ---------------------------------------------------------------- float model


def unit(a, d):
    return np.array([math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d)])


class Pair:
    def __init__(self, row):
        self.row = row
        st = []
        for i in "12":
            v = {k: float(row[k + i]) for k in AST}
            s = v["scale"]
            sp, sa, sd = v["parallax_error"] * s, v["pmra_error"] * s, v["pmdec_error"] * s
            ca, cd, cad = v["parallax_pmra_corr"], v["parallax_pmdec_corr"], v["pmra_pmdec_corr"]
            cov = np.array([[sp * sp, ca * sp * sa, cd * sp * sd],
                            [ca * sp * sa, sa * sa, cad * sa * sd],
                            [cd * sp * sd, cad * sa * sd, sd * sd]])
            v["L"] = np.linalg.cholesky(cov)
            v["mu"] = np.array([v["pmra"], v["pmdec"]])
            a, d = math.radians(v["ra"]), math.radians(v["dec"])
            v["x"] = unit(a, d)
            v["east"] = np.array([-math.sin(a), math.cos(a), 0.0])
            v["north"] = np.array([-math.sin(d) * math.cos(a), -math.sin(d) * math.sin(a), math.cos(d)])
            st.append(v)
        x1, x2 = st[0]["x"], st[1]["x"]
        self.S = np.linalg.norm(x2 - x1) / 2
        self.C = np.linalg.norm(x2 + x1) / 2
        b = (x1 + x2) / np.linalg.norm(x1 + x2)
        e = (x2 - x1) / np.linalg.norm(x2 - x1)
        n = np.cross(x1, x2)
        n /= np.linalg.norm(n)
        a1, a2 = self.S * b + self.C * e, -self.S * b + self.C * e
        for v, a in zip(st, (a1, a2)):
            v["rot"] = np.array([[v["east"] @ a, v["north"] @ a], [v["east"] @ n, v["north"] @ n]])
        self.st = st
        self.c = 2 * self.S * VMAX

    def mass(self, p, f):
        out = 0.0
        for v, pi, fi in zip(self.st, p, f):
            g = v["G"] + 5 * np.log10(pi / 100) - 2.5 * np.log10(1 + fi / v["F"])
            out = out + 10 ** (PC[0] + g * (PC[1] + g * (PC[2] + g * (PC[3] + g * PC[4]))))
        return out

    def geometry(self, u10, u20):
        """Vectorised over arrays u10,u20: parallaxes, r, y0 (2,..), Q' (2,2,..), J pieces."""
        s1, s2 = self.st
        p1 = s1["parallax"] + s1["L"][0, 0] * u10
        p2 = s2["parallax"] + s2["L"][0, 0] * u20
        d1, d2 = AF / p1, AF / p2
        r = np.sqrt(self.C ** 2 * (d2 - d1) ** 2 + self.S ** 2 * (d1 + d2) ** 2)
        m1 = s1["mu"][:, None] + s1["L"][1:, 0][:, None] * np.ravel(u10)[None]
        m2 = s2["mu"][:, None] + s2["L"][1:, 0][:, None] * np.ravel(u20)[None]
        tw1 = (s1["rot"] @ m1) * (KF / np.ravel(p1))
        tw2 = (s2["rot"] @ m2) * (KF / np.ravel(p2))
        D = np.array([self.C, 1.0])
        y0 = (tw2 - tw1) * D[:, None]
        G1 = D[:, None] * (s1["rot"] @ s1["L"][1:, 1:])   # 2x2, times K/p1
        G2 = D[:, None] * (s2["rot"] @ s2["L"][1:, 1:])
        Q1, Q2 = G1 @ G1.T, G2 @ G2.T
        k1, k2 = (KF / np.ravel(p1)) ** 2, (KF / np.ravel(p2)) ** 2
        Q = Q1[:, :, None] * k1 + Q2[:, :, None] * k2
        return np.ravel(p1), np.ravel(p2), np.ravel(r), y0, Q

    def phi_primal(self, y0, Q, b):
        """Upper bound (attained) on min phi over the ellipse {y0+sqrt(b)Gw,|w|<=1}; returns phi, y*."""
        # Cholesky of Q (2x2) per column
        l11 = np.sqrt(Q[0, 0]); l21 = Q[1, 0] / l11; l22 = np.sqrt(np.maximum(Q[1, 1] - l21 ** 2, 0))
        sb = np.sqrt(np.maximum(b, 0))
        cw, sw = np.cos(TH)[:, None], np.sin(TH)[:, None]
        Y1 = y0[0][None] + sb * l11 * cw
        Y2 = y0[1][None] + sb * (l21 * cw + l22 * sw)
        ph = np.maximum(np.abs(Y1) - self.c, 0) ** 2 + Y2 ** 2
        k = np.argmin(ph, axis=0)
        idx = np.arange(ph.shape[1])
        best = ph[k, idx]
        ys = np.stack([Y1[k, idx], Y2[k, idx]])
        # interior candidate: target point on the segment closest to the centre
        t = np.stack([np.clip(y0[0], -self.c, self.c), np.zeros_like(y0[0])])
        dy = t - y0
        w1 = dy[0] / l11; w2 = (dy[1] - l21 * w1) / np.where(l22 > 0, l22, 1e-300)
        inside = w1 ** 2 + w2 ** 2 <= b * (1 - 1e-12)
        best = np.where(inside, 0.0, best)
        ys = np.where(inside[None], t, ys)
        return best, ys

    def objective(self, u10, u20, beta, psi):
        u10, u20, beta, psi = map(np.atleast_1d, (u10, u20, beta, psi))
        p1, p2, r, y0, Q = self.geometry(u10, u20)
        b = R2 - u10 ** 2 - u20 ** 2 - beta
        sb = np.sqrt(np.maximum(beta, 0))
        f1, f2 = sb * np.cos(psi), sb * np.sin(psi)
        M = self.mass((p1, p2), (f1, f2))
        ph, ys = self.phi_primal(y0, Q, b)
        L = r * ph / (2 * BF * M)
        L = np.where(b >= 0, L, np.inf)
        return L, ys

    def search(self):
        """Return (Lmin, witness8) with witness8=(u10,u11,u12,u20,u21,u22,f1,f2)."""
        s1, s2 = self.st
        # flux direction of steepest mass increase at the centre
        g = []
        for v in self.st:
            gg = v["G"] + 5 * math.log10(v["parallax"] / 100)
            dP = PC[1] + gg * (2 * PC[2] + gg * (3 * PC[3] + gg * 4 * PC[4]))
            g.append(-2.5 * dP * 10 ** (PC[0] + gg * (PC[1] + gg * (PC[2] + gg * (PC[3] + gg * PC[4])))) / v["F"])
        psi0 = math.atan2(g[1], g[0])
        L0, _ = self.objective(0.0, 0.0, 0.0, psi0)
        cand = [(float(L0[0]), (0.0, 0.0, 0.0, psi0))]
        # minimum-cost equal-parallax point (sigma1 u10 - sigma2 u20 = p2 - p1)
        sg1, sg2 = s1["L"][0, 0], s2["L"][0, 0]
        dl = s2["parallax"] - s1["parallax"]
        e2 = sg1 ** 2 + sg2 ** 2
        if dl * dl / e2 < R2:
            ue = (sg1 * dl / e2, -sg2 * dl / e2)
            Le, _ = self.objective(ue[0], ue[1], 0.0, psi0)
            cand.append((float(Le[0]), (ue[0], ue[1], 0.0, psi0)))
            cand.sort(key=lambda t: t[0])
        if cand[0][0] >= float(LAM) * 0.999:
            gr = np.linspace(-5, 5, 41)
            U1, U2 = np.meshgrid(gr, gr)
            U1, U2 = U1.ravel(), U2.ravel()
            keep = U1 ** 2 + U2 ** 2 <= R2
            U1, U2 = U1[keep], U2[keep]
            for beta in (0.0, 1.0, 4.0):
                L, _ = self.objective(U1, U2, np.full_like(U1, beta), np.full_like(U1, psi0))
                for k in np.argsort(L)[:4]:
                    cand.append((float(L[k]), (U1[k], U2[k], beta, psi0)))
            cand.sort(key=lambda t: t[0])
            from scipy.optimize import minimize
            best = cand[0]
            for Lc, x0 in cand[:6]:
                def fun(z):
                    u10, u20, sbeta, psi = z
                    return float(self.objective(u10, u20, sbeta ** 2, psi)[0][0])
                z0 = np.array([x0[0], x0[1], math.sqrt(x0[2]), x0[3]])
                res = minimize(fun, z0, method="Nelder-Mead",
                               options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 4000})
                if res.fun < best[0]:
                    best = (float(res.fun), (res.x[0], res.x[1], res.x[2] ** 2, res.x[3]))
            cand = [best]
        Lmin, (u10, u20, beta, psi) = cand[0]
        return Lmin, self.witness(u10, u20, beta, psi)

    def witness(self, u10, u20, beta, psi):
        """Turn an outer point into the full 8-coordinate state using the optimal ellipse point."""
        u10, u20 = float(u10), float(u20)
        p1, p2, r, y0, Q = self.geometry(np.array([u10]), np.array([u20]))
        b = (R2 - u10 ** 2 - u20 ** 2 - beta) * (1 - 1e-9)
        ph, ys = self.phi_primal(y0, Q, np.array([b]))
        s1, s2 = self.st
        D = np.array([self.C, 1.0])
        J = np.hstack([-(KF / p1[0]) * (s1["rot"] @ s1["L"][1:, 1:]), (KF / p2[0]) * (s2["rot"] @ s2["L"][1:, 1:])])
        dDelta = (ys[:, 0] - y0[:, 0]) / D
        uf = J.T @ np.linalg.solve(J @ J.T, dDelta)
        sb = math.sqrt(max(beta, 0))
        w = [u10, uf[0], uf[1], u20, uf[2], uf[3], sb * math.cos(psi), sb * math.sin(psi)]
        tot = sum(x * x for x in w)
        if tot > R2 * (1 - 1e-10):
            w = [x * math.sqrt(R2 * (1 - 1e-10) / tot) for x in w]
        return w

    def dual_dir(self, y0, Q, b):
        """Direction n maximising n.y0 - sqrt(b n^T Q n) - c|n1| on the unit circle (float)."""
        n1, n2 = np.cos(TH), np.sin(TH)
        h = n1 * y0[0] + n2 * y0[1] - np.sqrt(np.maximum(b, 0) * (Q[0, 0] * n1 * n1 + 2 * Q[0, 1] * n1 * n2 + Q[1, 1] * n2 * n2)) - self.c * np.abs(n1)
        k = int(np.argmax(h))
        return float(n1[k]), float(n2[k]), float(h[k])


# ---------------------------------------------------------------- interval model

iv.dps = 30


def I(x):
    if isinstance(x, Fraction):
        return iv.mpf(x.numerator) / x.denominator
    return iv.mpf(x)


def fm(x):
    return (float(x.a) + float(x.b)) / 2


def sq(x):
    return x ** 2


class IPair:
    """Interval version built from the decimal strings (outward-rounded)."""

    def __init__(self, row):
        self.K = I(149597870700) / 31557600000
        self.A = I(648000000) / iv.pi
        self.B = I(132712440018000) / 149597870700
        self.LAM = I(LAM)
        self.PC = [iv.mpf(s) for s in PCS]
        st = []
        for i in "12":
            v = {k: iv.mpf(row[k + i]) for k in AST}
            s = v["scale"]
            sp, sa, sd = v["parallax_error"] * s, v["pmra_error"] * s, v["pmdec_error"] * s
            ca, cd, cad = v["parallax_pmra_corr"], v["parallax_pmdec_corr"], v["pmra_pmdec_corr"]
            # Cholesky of [[sp^2, ca sp sa, cd sp sd],[.., sa^2, cad sa sd],[.., .., sd^2]]
            l00 = sp
            l10, l20 = ca * sa, cd * sd
            l11sq = sa * sa - l10 * l10
            assert l11sq.a > 0
            l11 = iv.sqrt(l11sq)
            l21 = (cad * sa * sd - l20 * l10) / l11
            l22sq = sd * sd - l20 * l20 - l21 * l21
            assert l22sq.a > 0, "covariance not positive definite"
            l22 = iv.sqrt(l22sq)
            v["L"] = (l00, l10, l20, l11, l21, l22)
            a = v["ra"] * iv.pi / 180
            d = v["dec"] * iv.pi / 180
            v["x"] = [iv.cos(d) * iv.cos(a), iv.cos(d) * iv.sin(a), iv.sin(d)]
            v["east"] = [-iv.sin(a), iv.cos(a), iv.mpf(0)]
            v["north"] = [-iv.sin(d) * iv.cos(a), -iv.sin(d) * iv.sin(a), iv.cos(d)]
            st.append(v)
        x1, x2 = st[0]["x"], st[1]["x"]
        dif = [b - a for a, b in zip(x1, x2)]
        sm = [a + b for a, b in zip(x1, x2)]
        nd, ns = iv.sqrt(sum(sq(t) for t in dif)), iv.sqrt(sum(sq(t) for t in sm))
        self.S, self.C = nd / 2, ns / 2
        e = [t / nd for t in dif]
        b = [t / ns for t in sm]
        n = [x1[1] * x2[2] - x1[2] * x2[1], x1[2] * x2[0] - x1[0] * x2[2], x1[0] * x2[1] - x1[1] * x2[0]]
        nn = iv.sqrt(sum(sq(t) for t in n))
        n = [t / nn for t in n]
        self.b, self.e, self.n = b, e, n
        a1 = [self.S * bb + self.C * ee for bb, ee in zip(b, e)]
        a2 = [-self.S * bb + self.C * ee for bb, ee in zip(b, e)]
        dot = lambda u, w: sum(x * y for x, y in zip(u, w))
        for v, a in zip(st, (a1, a2)):
            v["a"] = a
            v["rot"] = ((dot(v["east"], a), dot(v["north"], a)), (dot(v["east"], n), dot(v["north"], n)))
        self.st = st
        self.c = 2 * self.S * VMAX

    def m(self, v, p, f):
        g = v["G"] + 5 * iv.log(p / 100) / iv.log(10) - 5 * iv.log(1 + f / v["F"]) / (2 * iv.log(10))
        P = self.PC
        return iv.mpf(10) ** (P[0] + g * (P[1] + g * (P[2] + g * (P[3] + g * P[4])))), g

    # ---- direct 3D evaluation of a witness (exact dyadic coordinates)
    def check_witness(self, w):
        W = [I(Fraction(x)) for x in w]
        cost = sum(sq(x) for x in W)
        s1, s2 = self.st
        pos, vel, M, gs = [], [], 0, []
        for v, (u0, u1, u2), f in zip(self.st, (W[0:3], W[3:6]), W[6:8]):
            l00, l10, l20, l11, l21, l22 = v["L"]
            p = v["parallax"] + l00 * u0
            assert p.a > 0
            ma = v["pmra"] + l10 * u0 + l11 * u1
            md = v["pmdec"] + l20 * u0 + l21 * u1 + l22 * u2
            d = self.A / p
            pos.append([d * x for x in v["x"]])
            vel.append([self.K / p * (ma * ea + md * no) for ea, no in zip(v["east"], v["north"])])
            mm, g = self.m(v, p, f)
            M = M + mm
            gs.append(g)
        # choose RVs: mean m clipped to |m|<=V cancels the e-component as far as possible,
        # difference cancels the b-component exactly (in exact arithmetic).
        dot = lambda u, w: sum(x * y for x, y in zip(u, w))
        dT = [b - a for a, b in zip(vel[0], vel[1])]      # tangential difference
        # e-component of tangential part, b-component
        te = dot(dT, self.e)
        tb = dot(dT, self.b)
        # dV = vr2 x2 - vr1 x1 + dT ; along e: S(vr1+vr2) + te ; along b: C(vr2-vr1) + tb
        # use float midpoints to pick RVs, then evaluate the full 3D difference rigorously
        mean = max(-VMAX, min(VMAX, -fm(te) / (2 * fm(self.S))))
        diff = -fm(tb) / fm(self.C)
        vr1, vr2 = I(Fraction(mean - diff / 2)), I(Fraction(mean + diff / 2))
        dV = [vr2 * x2 - vr1 * x1 + t for x1, x2, t in zip(self.st[0]["x"], self.st[1]["x"], dT)]
        dX = [b - a for a, b in zip(pos[0], pos[1])]
        v2 = sum(sq(t) for t in dV)
        r = iv.sqrt(sum(sq(t) for t in dX))
        lhs = r * v2
        rhs = 2 * self.B * self.LAM * M
        ok = cost.b <= R2 and lhs.b < rhs.a and abs((vr1 + vr2) / 2).b <= VMAX
        return ok, fm(cost), fm(lhs / (2 * self.B * M)), [fm(g) for g in gs]

    # ---- rigorous exclusion, version 2: mean-value flux bound and adaptive split in rho
    def box_bound2(self, X1, X2, dirs, T):
        """True if no admissible state has u10 in X1, u20 in X2 (any flux, any free PM, any RV)
        and L < lambda. T (Fraction) bounds 25 - u10^2 - u20^2 on the box from above.
        Uses M(f) <= M(p,0) + |f1| D1 + |f2| D2 <= M0 + kappa*rho (mean value theorem, Cauchy-Schwarz),
        and the proper-motion budget T - rho^2."""
        s1, s2 = self.st
        Ti = I(T)
        sT = iv.sqrt(Ti)
        Fb = iv.mpf([-sT.b, sT.b])
        p, base = [], []
        M0, kap2 = 0, 0
        for v, X in ((s1, X1), (s2, X2)):
            l00, l10, l20, l11, l21, l22 = v["L"]
            pp = v["parallax"] + l00 * X
            if pp.a <= 0:
                return False
            p.append(pp)
            k = self.K / pp
            ma = v["pmra"] + l10 * X
            md = v["pmdec"] + l20 * X
            base.append((k, ma, md))
            m0, _ = self.m(v, pp, iv.mpf(0))
            M0 = M0 + m0
            # |dm/df| = 2.5 m |P'(g)| / (F+f) over the whole flux range
            mf, g = self.m(v, pp, Fb)
            P = self.PC
            dP = P[1] + g * (2 * P[2] + g * (3 * P[3] + g * 4 * P[4]))
            D = 5 * mf * abs(dP) / (2 * (v["F"] + Fb))
            kap2 = kap2 + sq(iv.mpf(D.b))
        kap = iv.sqrt(kap2).b
        d1, d2 = self.A / p[0], self.A / p[1]
        rlo = iv.sqrt(sq(self.C * (d2 - d1)) + sq(self.S * (d1 + d2))).a
        need0 = 2 * self.B * self.LAM
        # per direction: lower bound of n.y0 - c|n1|, upper bound of n^T Q' n, norm
        pre = []
        for n in dirs:
            n1, n2 = I(n[0]), I(n[1])
            nC1 = n1 * self.C
            proj, qn = 0, 0
            for sgn, v, (k, ma, md) in ((-1, s1, base[0]), (1, s2, base[1])):
                l00, l10, l20, l11, l21, l22 = v["L"]
                (r00, r01), (r10, r11) = v["rot"]
                proj = proj + sgn * k * (nC1 * (r00 * ma + r01 * md) + n2 * (r10 * ma + r11 * md))
                a0 = nC1 * r00 + n2 * r10
                a1 = nC1 * r01 + n2 * r11
                qn = qn + k * k * (sq(a0 * l11 + a1 * l21) + sq(a1 * l22))
            norm = iv.sqrt(n1 * n1 + n2 * n2)
            pre.append(((proj - self.c * abs(n1)).a, qn.b, norm.b))

        def piece_ok(lo, hi):
            # rho in [lo, hi]: PM budget <= T - lo^2, mass <= M0 + kap*hi
            b = Ti - sq(iv.mpf(lo))
            if b.b < 0:
                return True
            best = None
            for A0, qn, nm in pre:
                s = (iv.mpf(A0) - iv.sqrt(iv.mpf(max(b.b, 0)) * qn)) / nm
                if s.a > 0 and (best is None or s.a > best):
                    best = s.a
            if best is None:
                return False
            return (rlo * sq(iv.mpf(best))).a > (need0 * (M0 + kap * iv.mpf(hi))).b

        stack = [(iv.mpf(0).a, sT.b, 0)]
        while stack:
            lo, hi, dep = stack.pop()
            if piece_ok(lo, hi):
                continue
            if dep >= 12:
                return False
            mid = (lo + hi) / 2
            stack += [(lo, mid, dep + 1), (mid, hi, dep + 1)]
        return True

    # ---- rigorous exclusion by branch and bound (version 1)
    def box_bound(self, X1, X2, n, lo_f, hi_f, T, sectors=0):
        """Return True if the box (u10 in X1, u20 in X2, flux norm in [lo_f,hi_f]) has no solution."""
        s1, s2 = self.st
        b_mu = (I(T) - I(lo_f) ** 2).b       # upper bound of the proper-motion budget
        if b_mu < 0:
            return True
        p = []
        y = [iv.mpf(0), iv.mpf(0)]
        qn = 0
        M = 0
        n1, n2 = I(n[0]), I(n[1])
        nC1 = n1 * self.C
        for sgn, v, X in ((-1, s1, X1), (1, s2, X2)):
            l00, l10, l20, l11, l21, l22 = v["L"]
            pp = v["parallax"] + l00 * X
            if pp.a <= 0:
                return False
            p.append(pp)
            k = self.K / pp
            ma = v["pmra"] + l10 * X
            md = v["pmdec"] + l20 * X
            (r00, r01), (r10, r11) = v["rot"]
            t = k * (r00 * ma + r01 * md)
            w = k * (r10 * ma + r11 * md)
            y[0] = y[0] + sgn * t
            y[1] = y[1] + sgn * w
            # J column block: rot @ [[l11,0],[l21,l22]] scaled by k; projected on D n
            a0 = nC1 * r00 + n2 * r10   # (D n)^T rot, component east
            a1 = nC1 * r01 + n2 * r11   # component north
            c1 = a0 * l11 + a1 * l21
            c2 = a1 * l22
            qn = qn + k * k * (c1 * c1 + c2 * c2)
            if not sectors:
                F = iv.mpf([-hi_f, hi_f])
                mm, g = self.m(v, pp, F)
                M = M + mm
        if sectors:
            # flux vector f = rho (cos psi, sin psi), rho in [lo,hi], psi in one of `sectors` arcs
            rho = iv.mpf([I(lo_f).a, hi_f])
            Mb = None
            for s in range(sectors):
                psi = iv.mpf([(2 * iv.pi * s / sectors).a, (2 * iv.pi * (s + 1) / sectors).b])
                ms = self.m(s1, p[0], rho * iv.cos(psi))[0] + self.m(s2, p[1], rho * iv.sin(psi))[0]
                Mb = ms.b if Mb is None else max(Mb, ms.b)
            M = iv.mpf(Mb)
        proj = nC1 * y[0] + n2 * y[1]
        norm = iv.sqrt(n1 * n1 + n2 * n2)
        sep = (proj - iv.sqrt(iv.mpf(b_mu) * qn) - self.c * abs(n1)) / norm
        if sep.a <= 0:
            return False
        d1, d2 = self.A / p[0], self.A / p[1]
        r = iv.sqrt(sq(self.C * (d2 - d1)) + sq(self.S * (d1 + d2)))
        return (r * sq(iv.mpf(sep.a))).a > (2 * self.B * self.LAM * M).b


def exclude(pair, ipair, max_boxes=400000, init=None):
    """Cover u10,u20 in [-5,5]^2 (exact dyadic boxes). Returns (True, boxes) or (False, info)."""
    stack = [init or (Fraction(-5), Fraction(5), Fraction(-5), Fraction(5))]
    boxes = 0
    while stack:
        a1, b1, a2, b2 = stack.pop()
        boxes += 1
        if boxes > max_boxes:
            return False, ("limit", boxes)
        lo1 = Fraction(0) if a1 <= 0 <= b1 else min(a1 * a1, b1 * b1)
        lo2 = Fraction(0) if a2 <= 0 <= b2 else min(a2 * a2, b2 * b2)
        T = R2 - lo1 - lo2
        if T < 0:
            continue
        X1, X2 = iv.mpf([I(a1).a, I(b1).b]), iv.mpf([I(a2).a, I(b2).b])
        # float direction at the box centre
        c1, c2 = float((a1 + b1) / 2), float((a2 + b2) / 2)
        _, _, _, y0, Q = pair.geometry(np.array([c1]), np.array([c2]))
        Tf = float(T)
        n1, n2, h = pair.dual_dir(y0, Q, Tf)
        n = (Fraction(n1), Fraction(n2))
        sT = math.sqrt(Tf)
        done = False
        if MODE.get("v2"):
            dirs = []
            for fr in (1.0, 0.75, 0.5, 0.25, 0.02):
                m1, m2, _ = pair.dual_dir(y0, Q, Tf * fr)
                dirs.append((Fraction(m1), Fraction(m2)))
            if ipair.box_bound2(X1, X2, dirs, T):
                continue
            if b1 - a1 < Fraction(1, 2 ** 30):
                return False, ("tiny", float(a1), float(a2), h)
            if b1 - a1 >= b2 - a2:
                m = (a1 + b1) / 2
                stack += [(a1, m, a2, b2), (m, b1, a2, b2)]
            else:
                m = (a2 + b2) / 2
                stack += [(a1, b1, a2, m), (a1, b1, m, b2)]
            continue
        for k in ((1, 4) if b1 - a1 > Fraction(1, 64) else (1, 8, 64)):
            # flux-norm pieces [lo_j, hi_j] covering [0, sqrt(T)]; last upper end is rigorous sqrt(T)
            edges = [Fraction(sT * j / k) for j in range(k)]
            ok = True
            for j in range(k):
                lo = edges[j]
                hi_f = iv.sqrt(I(T)).b if j == k - 1 else I(edges[j + 1]).b
                nj = n
                if j:
                    m1, m2, _ = pair.dual_dir(y0, Q, max(Tf - float(lo) ** 2, 0.0))
                    nj = (Fraction(m1), Fraction(m2))
                if not ipair.box_bound(X1, X2, nj, lo, hi_f, T, 0 if k < 64 else 24):
                    ok = False
                    break
            if ok:
                done = True
                break
            if h <= 0:
                break
        if done:
            continue
        if b1 - a1 < Fraction(1, 2 ** 30):
            return False, ("tiny", float(a1), float(a2), h)
        if b1 - a1 >= b2 - a2:
            m = (a1 + b1) / 2
            stack += [(a1, m, a2, b2), (m, b1, a2, b2)]
        else:
            m = (a2 + b2) / 2
            stack += [(a1, b1, a2, m), (a1, b1, m, b2)]
    return True, boxes


MODE = {"float": False, "maxbox": 400000}


def certify(args):
    """Rigorous stage from a float result: verify the witness or run the exclusion."""
    row, fl = args
    t0 = time.time()
    ipair = IPair(row)
    res = {"model": row["model"], "row1": row["row1"], "bin": row["bin"], "Lfloat": fl["Lfloat"]}
    if fl["state"] == "w":
        w = [float.fromhex(x) for x in fl["witness"]]
        ok, cost, L, gs = ipair.check_witness(w)
        res.update(wcost=cost, wL=L, gmin=min(gs), gmax=max(gs))
        if ok:
            res.update(state="W", sec=time.time() - t0)
            return res
    ok, info = exclude(Pair(row), ipair, MODE["maxbox"])
    res.update(state="N" if ok else "U", info=info, sec=time.time() - t0)
    return res


def deep_task(args):
    """One sub-square of [-5,5]^2 for a single (model,row); used to parallelise hard exclusions."""
    row, i, j, k, maxbox = args
    w = Fraction(10, k)
    init = (Fraction(-5) + i * w, Fraction(-5) + (i + 1) * w, Fraction(-5) + j * w, Fraction(-5) + (j + 1) * w)
    t0 = time.time()
    ok, info = exclude(Pair(row), IPair(row), maxbox, init)
    if not ok or time.time() - t0 > 30:
        print(row["model"], row["row1"], i, j, ok, info, round(time.time() - t0), file=sys.stderr, flush=True)
    return row["model"], row["row1"], i, j, ok, info


def deep(rows, workers, k=32, maxbox=200000):
    tasks = [(r, i, j, k, maxbox) for r in rows for i in range(k) for j in range(k)]
    with Pool(workers) as pool:
        out = pool.map(deep_task, tasks, chunksize=1)
    res = {}
    for m, r1, i, j, ok, info in out:
        d = res.setdefault((m, r1), {"ok": True, "boxes": 0, "fail": []})
        if ok:
            d["boxes"] += info
        else:
            d["ok"] = False
            d["fail"].append((i, j, info))
    return [{"model": m, "row1": r1, **d} for (m, r1), d in res.items()]


def work(row):
    t0 = time.time()
    pair = Pair(row)
    Lmin, w = pair.search()
    res = {"model": row["model"], "row1": row["row1"], "bin": row["bin"], "Lfloat": Lmin}
    if MODE["float"]:
        res["state"] = "w" if Lmin < float(LAM) else "n"
        res["witness"] = [x.hex() for x in w]
        res["sec"] = time.time() - t0
        return res
    ipair = IPair(row)
    if Lmin < float(LAM):
        ok, cost, L, gs = ipair.check_witness(w)
        res.update(witness=[x.hex() for x in w], wcost=cost, wL=L, g=gs)
        if ok:
            res["state"] = "W"
            res["sec"] = time.time() - t0
            return res
    ok, info = exclude(pair, ipair, MODE["maxbox"])
    res["state"] = "N" if ok else "U"
    print(row["model"], row["row1"], res["state"], info, round(time.time() - t0, 1), file=sys.stderr, flush=True)
    res["info"] = info
    res["sec"] = time.time() - t0
    return res


def main():
    inp, out = sys.argv[1], sys.argv[2]
    workers = int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 1
    only = sys.argv[sys.argv.index("--only") + 1].split(",") if "--only" in sys.argv else None
    rows = [r for r in csv.DictReader(open(inp), delimiter="\t") if only is None or r["model"] in only]
    if "--rows" in sys.argv:
        keep = set(sys.argv[sys.argv.index("--rows") + 1].split(","))
        rows = [r for r in rows if r["row1"] in keep]
    MODE["float"] = "--float" in sys.argv
    MODE["v2"] = "--v2" in sys.argv
    if "--maxbox" in sys.argv:
        MODE["maxbox"] = int(sys.argv[sys.argv.index("--maxbox") + 1])
    if "--controls" in sys.argv:
        # negative/positive controls on the decision procedures themselves
        for r in rows:
            pair, ipair = Pair(r), IPair(r)
            Lmin, w = pair.search()
            tag = f"{r['model']} {r['row1']} Lfloat={Lmin:.6f}"
            if Lmin < float(LAM):
                ok, cost, L, _ = ipair.check_witness(w)
                big = [x * math.sqrt(1.01 * R2 / sum(y * y for y in w)) for x in w]
                ok_big = ipair.check_witness(big)[0]
                ipair.LAM = I(Fraction(L * 0.99))
                ok_lam = ipair.check_witness(w)[0]
                ipair.LAM = I(LAM)
                ex = exclude(pair, ipair, 3000)
                print(tag, "witness", ok, "| cost*1.01 accepted:", ok_big, "| lambda=0.99L accepted:", ok_lam,
                      "| exclusion claimed:", ex[0], flush=True)
            else:
                res = {}
                for f in (0.99, 1.01):
                    ipair.LAM = I(Fraction(Lmin * f))
                    res[f] = exclude(pair, ipair, 20000)
                print(tag, "exclude at 0.99*Lmin:", res[0.99], "| at 1.01*Lmin:", res[1.01], flush=True)
        return
    if "--deep" in sys.argv:
        pick = set(tuple(x.split(":")) for x in sys.argv[sys.argv.index("--deep") + 1].split(","))
        rows = [r for r in rows if (r["model"], r["row1"]) in pick]
        res = deep(rows, workers, maxbox=MODE["maxbox"])
        json.dump(res, open(out, "w"), indent=0)
        for d in res:
            print(d["model"], d["row1"], d["ok"], d["boxes"], d["fail"][:3])
        return
    # resumable JSON-lines output
    done = set()
    try:
        for line in open(out):
            d = json.loads(line)
            done.add((d["model"], d["row1"]))
    except FileNotFoundError:
        pass
    rows = [r for r in rows if (r["model"], r["row1"]) not in done]
    fn, items = work, rows
    if "--certify" in sys.argv:
        fl = {}
        for line in open(sys.argv[sys.argv.index("--certify") + 1]):
            d = json.loads(line)
            fl[(d["model"], d["row1"])] = d
        fn = certify
        items = [(r, fl[(r["model"], r["row1"])]) for r in rows if (r["model"], r["row1"]) in fl]
        items.sort(key=lambda t: t[1]["state"] == "w")   # exclusions first
    with open(out, "a") as fo:
        if workers == 1:
            it = map(fn, items)
            pool = None
        else:
            pool = Pool(workers)
            it = pool.imap_unordered(fn, items, chunksize=1 if fn is certify else 8)
        for d in it:
            fo.write(json.dumps(d) + "\n")
            fo.flush()
        if pool:
            pool.close()
    res = [json.loads(line) for line in open(out)]
    from collections import Counter
    print(Counter((r["model"], r["state"]) for r in res))


if __name__ == "__main__":
    main()
