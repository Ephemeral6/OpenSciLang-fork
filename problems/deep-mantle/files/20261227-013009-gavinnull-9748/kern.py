"""Degree-s splitting responses of one Stoneley mode to (i) density at fixed velocities,
(ii) VP at fixed density and VS, (iii) VS at fixed density and VP, on height sub-layers above
the CMB, and (iv) CMB topography.  s = 0 finite-difference checks for VP, VS and topography.
Reuses nm.py / prem.py (normal-mode solver of record 20261226-134121-gavinnull-0687).
Usage: python kern.py 2S25  -> prints one JSON line and writes kern_2S25.json
Units: responses in uHz per unit fractional perturbation of the degree-s coefficient
(B, P, S) or uHz per km of topography coefficient (H).  Topography > 0 = CMB moved outward."""
import json, sys, time
import numpy as np
from scipy.optimize import brentq
import nm, prem

CUTS = [0, 25, 50, 75, 100, 150, 191, 200, 250, 300, 391]
SUBS = list(zip(CUTS[:-1], CUTS[1:]))
SDEG = (0, 2, 4, 6, 8, 10)
MODES = {"1S11": (1, 11, 2347.53), "1S12": (1, 12, 2555.05), "1S13": (1, 13, 2766.23),
         "1S14": (1, 14, 2975.77), "2S15": (2, 15, 3240.87), "2S16": (2, 16, 3443.46),
         "2S17": (2, 17, 3657.41), "2S25": (2, 25, 5398.23), "3S26": (3, 26, 5620.48)}


class VModel(nm.Model):
    """PREM with relative VP / VS perturbations (h0, h1, eps) applied to the 1 s reference
    velocities before the dispersion correction (density unchanged)."""
    def __init__(self, vp=(), vs=(), **kw):
        super().__init__(**kw)
        self.vp, self.vs = list(vp), list(vs)

    def fac(self, lst, r):
        return 1.0 + sum(e for h0, h1, e in lst if nm.RC + h0 - 1e-9 <= r <= nm.RC + h1 + 1e-9)

    def props(self, k, r, w):
        r0, r1, i, eps = self.sub[k]
        rho, vpv, vph, vsv, vsh, eta, qm, qk = prem.layer_props(i, r)
        if i not in prem.FLUID:
            rm = 0.5 * (r0 + r1)  # whole sub-layer is in or out
            fp, fs = self.fac(self.vp, rm), self.fac(self.vs, rm)
            vpv, vph, vsv, vsh = vpv * fp, vph * fp, vsv * fs, vsh * fs
        rho = rho * (1 + eps) * 1000 / nm.RHO0
        vpv, vph, vsv, vsh = (v * 1000 / nm.VU for v in (vpv, vph, vsv, vsh))
        A, C, Lm, N = rho * vph ** 2, rho * vpv ** 2, rho * vsv ** 2, rho * vsh ** 2
        F = eta * (A - 2 * Lm)
        lnf = np.log(nm.to_uHz(w) * 1e-6) if self.disp else 0.0
        qmu = 2 / (np.pi * qm) * lnf if qm > 0 else 0.0
        qka = 2 / (np.pi * qk) * lnf
        kap = (C + 4 * A - 4 * N + 4 * F) / 9
        mu = (C + A + 6 * Lm + 5 * N - 2 * F) / 15
        dk, dm = kap * qka, mu * qmu
        return (rho, A + dk + 4 / 3 * dm, C + dk + 4 / 3 * dm, F + dk - 2 / 3 * dm,
                Lm * (1 + qmu), N * (1 + qmu))


def dmod(m0, rows, w, which, h=1e-6):
    """d(A,C,F,L,N)/d eps for a uniform relative VP or VS change, row by row (solid rows)."""
    kw = lambda e: dict(vp=[(-1e4, 1e4, e)]) if which == "P" else dict(vs=[(-1e4, 1e4, e)])
    mp, mm = VModel(**kw(h)), VModel(**kw(-h))
    out = np.zeros((len(rows), 5))
    for j, q in enumerate(rows):
        if q["fluid"]:
            continue
        a = np.array(mp.props(q["k"], q["r"], w)[1:]); b = np.array(mm.props(q["k"], q["r"], w)[1:])
        out[j] = (a - b) / (2 * h)
    return out


def velocity_response(w, rows, l, s, h0, h1, D, nq=120):
    """delta omega / gaunt for delta ln v = Y_s0 in h0<h<h1 (only elastic energy changes)."""
    k2 = l * (l + 1.0)
    mu, wq = np.polynomial.legendre.leggauss(nq); wq = 2 * np.pi * wq
    st = np.sqrt(1 - mu ** 2); cot = mu / st
    Y, Yt, Ytt = nm.ylm0(l, mu)
    Ys = np.ones_like(mu) if s == 0 else nm.ylm0(s, mu)[0]
    get = lambda key: np.array([q[key] for q in rows], float)
    x = get("r") / nm.RE; rr = get("r")
    U, V, Up, Vp = (get(k) for k in ("U", "V", "Up", "Vp"))
    ks = np.array([q["k"] for q in rows])
    inl = np.zeros(len(x), bool)
    for kk in set(ks):
        idx = np.where(ks == kk)[0]
        if (not rows[idx[0]]["fluid"]) and rr[idx].min() >= nm.RC + h0 - 1e-9 and rr[idx].max() <= nm.RC + h1 + 1e-9:
            inl[idx] = True
    ur = U[:, None] * Y[None]; ut = V[:, None] * Yt[None]
    err = Up[:, None] * Y[None]
    ett = (V[:, None] * Ytt[None] + ur) / x[:, None]
    epp = (ur + V[:, None] * cot[None] * Yt[None]) / x[:, None]
    ert = 0.5 * (Vp[:, None] * Yt[None] - ut / x[:, None] + U[:, None] * Yt[None] / x[:, None])
    dA, dC, dF, dL, dN = (D[:, i][:, None] for i in range(5))
    delas = (dC * err ** 2 + dA * (ett ** 2 + epp ** 2) + 2 * (dA - 2 * dN) * ett * epp
             + 2 * dF * err * (ett + epp) + 4 * dL * ert ** 2)
    rad = (delas * Ys[None]) @ wq
    term = nm.sublayer_trapz(rows, np.where(inl, rad, 0.0) * x ** 2)
    T2 = nm.sublayer_trapz(rows, get("rho") * (U ** 2 + k2 * V ** 2) * x ** 2)
    gaunt = np.sum(wq * Y * Ys * Y)
    return term / (2 * w * T2) / gaunt


def topo_response(w, rows, l, s):
    """CMB topography kernel: C r^2 [E_rho - 2 T_r (U' - t_s V/(2r))], [] = inner (core) minus
    outer (mantle) side; E_rho as in nm.reduced_formula (incl. nonlocal J).  Returns
    domega/gaunt per unit nondimensional outward displacement of the Y_s0 coefficient."""
    get = lambda key: np.array([q[key] for q in rows], float)
    x = get("r") / nm.RE
    U, V, Up, Vp, y5, B, rho, g = (get(k) for k in ("U", "V", "Up", "Vp", "P", "B", "rho", "g"))
    A, C, F, Lm, N = (get(k) for k in ("A", "C", "F", "L", "N"))
    ks = np.array([q["k"] for q in rows])
    b = l * (l + 1.0); ts = s * (s + 1.0); j = b - ts / 2
    eta = np.where(A - 2 * Lm != 0, F / np.where(A - 2 * Lm == 0, 1, A - 2 * Lm), 1.0)
    P = -y5; Pp = -(4 * np.pi * rho * U + B)
    Yv = (2 * U - b * V) / x; X = np.nan_to_num(Vp) + (U - V) / x
    EP = C * Up ** 2 + 2 * eta * A * Up * Yv + A * Yv ** 2
    ES = Lm * j * X ** 2 + N * ((2 * j * (j - 1) - b * b) * (V / x) ** 2 - Yv ** 2) - 4 * eta * Lm * Up * Yv
    Bf = rho * ((2 * b + ts / 2) * U * V - 4 * U ** 2) / x
    Df = ts * rho * (U ** 2 - 1.5 * U * V + b * V ** 2 + 0.5 * x * (U * np.nan_to_num(Vp) - V * Up)) / x ** 2

    def cum(vals):
        out = np.zeros_like(x); tot = 0.0
        for i in range(len(x)):
            if i > 0 and ks[i] == ks[i - 1]:
                tot += 0.5 * (vals[i] + vals[i - 1]) * (x[i] - x[i - 1])
            out[i] = tot
        return out
    I1 = cum((s * Bf / x + Df) * x ** (s + 2))
    I2a = cum((-(s + 1) * Bf / x + Df) * x ** (1 - s)); I2 = I2a[-1] - I2a
    Jr = -4 * np.pi / (2 * s + 1) * (x ** (-(s + 1)) * I1 + x ** s * I2)
    Erho = EP + ES + rho * (2 * (U * Pp + j * V * P / x) - w * w * (U ** 2 + j * V ** 2)
                            + 2 * 4 * np.pi * rho * U ** 2 + g * ((j + b) * U * V - 4 * U ** 2) / x + Jr)
    Tr = C * Up + F * Yv
    G = Erho - 2 * Tr * (Up - ts * V / (2 * x))
    rc = np.abs(get("r") - nm.RC) < 1e-9
    fl = get("fluid").astype(bool)
    i_in = np.where(rc & fl)[0][-1]; i_out = np.where(rc & ~fl)[0][0]
    T2 = nm.sublayer_trapz(rows, rho * (U ** 2 + b * V ** 2) * x ** 2)
    xc = nm.RC / nm.RE
    return xc ** 2 * (G[i_in] - G[i_out]) / (2 * w * T2), dict(Tr_in=Tr[i_in], Tr_out=Tr[i_out])


def root(model, l, f, half=1.5):
    fn = lambda q: nm.integrate(model, l, nm.to_nd_omega(q))[0]
    return brentq(fn, f - half, f + half, xtol=1e-8)


def shifted_cmb_model(dr):
    """PREM with the CMB moved outward by dr km (core and mantle polynomials extended)."""
    L0, B0, E0 = list(prem.L), list(prem.BOUNDS), list(nm.EXTRA)
    prem.L[1] = (prem.L[1][0], nm.RC + dr) + prem.L[1][2:]
    prem.L[2] = (nm.RC + dr,) + prem.L[2][1:]
    prem.BOUNDS[:] = [q[0] for q in prem.L] + [prem.RE]
    nm.EXTRA = []
    try:
        m = nm.Model()
    finally:
        prem.L[:] = L0; prem.BOUNDS[:] = B0; nm.EXTRA = E0
    # the model keeps its own sub-layer table; props() looks up prem.L by index at call time,
    # so the polynomials (unchanged) are reused, only the boundary positions differ.
    return m


def main(name):
    n, l, fc = MODES[name]
    t0 = time.time()
    nm.EXTRA = [nm.RC + h for h in CUTS[1:]]
    m0 = nm.Model()
    f = root(m0, l, fc, half=3.0)
    w, rows = nm.eigfun(m0, l, f)
    rec = dict(f=f, ke300=nm.ke_near_cmb(rows, l))
    DP, DS = dmod(m0, rows, w, "P"), dmod(m0, rows, w, "S")
    for s in SDEG:
        bs = []
        for h0, h1 in SUBS:
            dw, gaunt = nm.density_response(w, rows, l, s, h0, h1, ys_const=(s == 0))[:2]
            bs.append(nm.to_uHz(dw / gaunt))
        rec[f"B{s}"] = bs
        rec[f"P{s}"] = [nm.to_uHz(velocity_response(w, rows, l, s, h0, h1, DP)) for h0, h1 in SUBS]
        rec[f"S{s}"] = [nm.to_uHz(velocity_response(w, rows, l, s, h0, h1, DS)) for h0, h1 in SUBS]
        h, aux = topo_response(w, rows, l, s)
        rec[f"H{s}"] = nm.to_uHz(h) / nm.RE  # uHz per km
    rec["traction_check"] = aux
    # s = 0 finite differences (uniform perturbation, re-solved eigenfrequency)
    ev, et = 2e-4, 0.2
    fd = {}
    for key, mk in (("P_0_100", lambda e: VModel(vp=[(0, 100, e)])),
                    ("S_0_100", lambda e: VModel(vs=[(0, 100, e)])),
                    ("P_100_391", lambda e: VModel(vp=[(100, 391, e)]))):
        fd[key] = (root(mk(ev), l, f) - root(mk(-ev), l, f)) / (2 * ev)
    nm.EXTRA = []
    fd["H"] = (root(shifted_cmb_model(et), l, f) - root(shifted_cmb_model(-et), l, f)) / (2 * et)
    quad = dict(P_0_100=sum(rec["P0"][:4]), S_0_100=sum(rec["S0"][:4]), P_100_391=sum(rec["P0"][4:]),
                H=rec["H0"])
    rec["fd_s0"] = fd; rec["quad_s0"] = quad
    rec["sec"] = time.time() - t0
    print(name, json.dumps(rec), flush=True)
    json.dump(rec, open(f"kern_{name}.json", "w"))


if __name__ == "__main__":
    for nme in sys.argv[1:]:
        main(nme)
