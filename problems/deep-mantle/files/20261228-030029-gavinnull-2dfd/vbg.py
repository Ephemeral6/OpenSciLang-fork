"""Independent check of the velocity-background crossover (OpenSciLang deep-mantle, task v84452e).
Inputs (downloaded separately): cst-coef.dat, SP12RTS..ES.sph, SP12RTS..EP.sph, TX2011_percent.r0.0-n4c.nc,
modes_obs_latlon.zip. Uses nm.py (own FEM normal modes + kernels). No code from the inputs is run."""
import sys, json, zipfile
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import sph_harm_y
import netCDF4
sys.path.insert(0, '.')
import nm

DL = sys.argv[1]
CMB, MOHO = 3480.0, 6346.6
EXTRA = [CMB + h for h in (100, 191, 200, 391, 491, 582, 591)]
MODES = [((1, 12), 2555.046), ((2, 16), 3443.445), ((2, 17), 3657.406), ((2, 25), 5398.204), ((3, 26), 5620.473)]
TRAIN, TEST = [0, 1, 2], [3, 4]
C_LOW = -2.0 - 0.3
INTERCEPT = {'fixed': -0.001991, 'raised': 0.003781}  # stoneley-depth, alpha=0 (not recomputed here)
out = {}


def log(*a):
    print(*a, flush=True)


# ---------- observations ----------
def read_cst(path):
    res, cur, buf = {}, None, []
    for line in open(path):
        t = line.split()
        if not t:
            continue
        try:
            v = [float(x) for x in t]
        except ValueError:
            continue
        if len(t) == 2 and all(x.lstrip('-').isdigit() for x in t):
            if cur is not None:
                res[cur] = buf
            cur, buf = (int(t[0]), int(t[1])), []
        elif cur is not None:
            buf.append(np.array(v))
    res[cur] = buf
    return res


cst = read_cst(DL + '/cst-coef.dat')
obs2 = {nl: cst[nl][0] for nl, _ in MODES}
err2 = {nl: cst[nl][1] for nl, _ in MODES}
D = {nl: float(np.sum(obs2[nl] ** 2)) for nl, _ in MODES}
log('obs degree-2', {str(k): list(v) for k, v in obs2.items()})
log('D_m', D)
out['D'] = {'%dS%d' % k: v for k, v in D.items()}


# ---------- SH utilities (complex orthonormal, Condon-Shortley phase) ----------
def grid_proj(field, lat, lon, lmax=2):
    """project gridded field (lat x lon, cell centred, cells +-dlat/2) onto complex Y_lm; area weights."""
    dlat = abs(lat[1] - lat[0])
    th = np.radians(90 - lat); ph = np.radians(lon)
    w = (np.sin(np.radians(lat + dlat / 2)) - np.sin(np.radians(lat - dlat / 2))) * np.radians(abs(lon[1] - lon[0]))
    TH, PH = np.meshgrid(th, ph, indexing='ij')
    W = w[:, None] * np.ones_like(PH)
    c = {}
    for l in range(lmax + 1):
        for m in range(0, l + 1):
            Y = sph_harm_y(l, m, TH, PH)
            c[(l, m)] = np.sum(field * np.conj(Y) * W)
    return c


def vec2(c):
    return np.array([c[(2, 0)].real, c[(2, 1)].real, c[(2, 1)].imag, c[(2, 2)].real, c[(2, 2)].imag])


def synth(cvec_by_l, TH, PH):
    """field from complex coefficients given as obs-style real vectors per degree."""
    f = np.zeros_like(TH)
    for l, v in cvec_by_l.items():
        f += v[0] * sph_harm_y(l, 0, TH, PH).real
        for m in range(1, l + 1):
            cm = v[2 * m - 1] + 1j * v[2 * m]
            f += 2 * np.real(cm * sph_harm_y(l, m, TH, PH))
    return f


# convention check against the authors' 5x5 degree map of 2S17 (degree 2 only)
z = zipfile.ZipFile(DL + '/latlon/modes_obs_latlon.zip')
arr = np.loadtxt(z.open('modes_obs_latlon/cst_02s17_lm-2_latlon.dat'))
TH = np.radians(90 - arr[:, 0]); PH = np.radians(arr[:, 1])
syn = synth({2: obs2[(2, 17)]}, TH, PH)
v_flip = obs2[(2, 17)].copy(); v_flip[[2, 4]] *= -1
syn_f = synth({2: v_flip}, TH, PH)
rms = lambda x: float(np.sqrt(np.mean(x ** 2)))
log('2S17 map check: rms(map)=%.4f rms(diff)=%.5f rms(diff, Im flipped)=%.4f' % (rms(arr[:, 2]), rms(arr[:, 2] - syn), rms(arr[:, 2] - syn_f)))
out['map_check_2S17'] = {'rms_map': rms(arr[:, 2]), 'rms_diff': rms(arr[:, 2] - syn), 'rms_diff_im_flipped': rms(arr[:, 2] - syn_f)}


# ---------- SP12RTS ----------
SPKNT = np.array([-1.00000, -0.78631, -0.59207, -0.41550, -0.25499, -0.10909, 0.02353, 0.14409, 0.25367, 0.35329,
                  0.44384, 0.52615, 0.60097, 0.66899, 0.73081, 0.78701, 0.83810, 0.88454, 0.92675, 0.96512, 1.00000])


def d3(x, y):  # derivative at x[0] of the quadratic through 3 points
    h, h2 = x[1] - x[0], x[2] - x[0]
    return (y[0] * (h * h - h2 * h2) + y[1] * h2 * h2 - y[2] * h * h) / (h * h2 * (h2 - h))


BASIS = []
for j in range(21):
    y = np.zeros(21); y[20 - j] = 1.0  # file block j (top first) -> knot 20-j
    s0 = d3(SPKNT[:3], y[:3])
    s1 = d3(SPKNT[::-1][:3], y[::-1][:3])
    BASIS.append(CubicSpline(SPKNT, y, bc_type=((1, s0), (1, s1))))


def read_sph(path):
    lines = open(path).read().splitlines()
    t = lines[0].split()
    lmax, nspl, mask = int(t[0]), int(t[2]), t[3]
    vals = np.array(' '.join(lines[1:]).split(), float)
    nv = (lmax + 1) ** 2
    npres = mask.count('1')
    return lmax, vals.reshape(npres, nv)


def sph_eval_coeffs(coef, rkm):
    xd = -1 + 2 * (np.asarray(rkm) - 3480.0) / (6346.619 - 3480.0)
    B = np.array([b(xd) for b in BASIS])  # 21 x n
    return B.T @ coef  # n x nv


def sph_deg2(coef, rkm):
    a = sph_eval_coeffs(coef, rkm)[:, 4:9]  # a20 a21 b21 a22 b22
    return np.stack([a[:, 0], a[:, 1] / 2, -a[:, 2] / 2, a[:, 3] / 2, -a[:, 4] / 2], axis=1)


def sph_grid(coef, lmax, rkm, lat, lon):
    a = sph_eval_coeffs(coef, [rkm])[0]
    TH, PH = np.meshgrid(np.radians(90 - lat), np.radians(lon), indexing='ij')
    f = np.zeros_like(TH); i = 0
    for l in range(lmax + 1):
        for m in range(0, l + 1):
            X = sph_harm_y(l, m, TH, 0 * TH).real
            if m == 0:
                f += a[i] * X; i += 1
            else:
                f += X * (a[i] * np.cos(m * PH) + a[i + 1] * np.sin(m * PH)); i += 2
    return f, a


lmS, cS = read_sph(DL + '/sp12x/SP12RTS_plotting/SP12RTS..ES.sph')
lmP, cP = read_sph(DL + '/sp12x/SP12RTS_plotting/SP12RTS..EP.sph')
lat2 = np.arange(-89, 90, 2.0); lon2 = np.arange(-179, 180, 2.0)
v, a2850 = sph_grid(cS, lmS, 6371 - 2850.0, lat2, lon2)
log('SP12RTS 2850 km: degree-0 mean = %.5f %%' % (100 * a2850[0] / np.sqrt(4 * np.pi)))
Wc = np.cos(np.radians(lat2))[:, None] * np.ones_like(v)
Lmap = np.where(v < -0.001, v, 0.0)
area = float(np.sum(Wc * (v < -0.001)) / np.sum(Wc))
log('mask area fraction = %.4f' % area)
L2 = vec2(grid_proj(Lmap, lat2, lon2))
# convention check: numerical projection of SP12RTS grid vs analytic (a-ib)/2
an = sph_deg2(cS, [6371 - 2850.0])[0]
num = vec2(grid_proj(v, lat2, lon2))
log('L2 (fraction) =', L2, ' | SP12 deg2 analytic', an, 'numeric', num, 'maxdiff', np.max(np.abs(an - num)))
out.update({'deg0_2850_percent': 100 * a2850[0] / np.sqrt(4 * np.pi), 'mask_area': area, 'L2': L2.tolist(),
            'sp12_deg2_proj_maxdiff': float(np.max(np.abs(an - num)))})

# ---------- TX2011 ----------
ds = netCDF4.Dataset(DL + '/TX2011_percent.r0.0-n4c.nc')
tdep = np.array(ds['depth'][:], float); tlat = np.array(ds['latitude'][:], float); tlon = np.array(ds['longitude'][:], float)
dvs = np.ma.filled(ds['dvs'][:], np.nan).astype(float)
log('TX2011 nan count', int(np.isnan(dvs).sum()), 'lat', tlat[0], tlat[-1], 'lon', tlon[0], tlon[-1])
TX2 = np.array([vec2(grid_proj(dvs[i] / 100.0, tlat, tlon)) for i in range(len(tdep))])  # fraction


def tx_at(rkm, method='linear'):
    d = np.clip(6371.0 - np.asarray(rkm), tdep[0], tdep[-1])
    if method == 'linear':
        return np.stack([np.interp(d, tdep, TX2[:, j]) for j in range(5)], axis=1)
    idx = np.array([np.argmin(np.abs(tdep - x)) for x in d])
    return TX2[idx]


# ---------- kernels and responses ----------
def responses(iso, txm='linear', mesh=None, p=5):
    R = []
    for (nl, f0) in MODES:
        n, l = nl
        mod = nm.Model(f0 * 1e-6, iso=iso, p=p, mesh_kw=dict(extra=EXTRA, **(mesh or {})))
        sol = mod.solve(l, (f0 - 15) * 1e-6, (f0 + 15) * 1e-6)
        f, vec, P = min(sol, key=lambda o: abs(o[0] * 1e6 - f0))
        mod = nm.Model(f, iso=iso, p=p, mesh_kw=dict(extra=EXTRA, **(mesh or {})))  # redo dispersion at own f
        sol = mod.solve(l, f - 15e-6, f + 15e-6)
        f, vec, P = min(sol, key=lambda o: abs(o[0] - f))
        fld = mod.fields(l, vec, P)
        K = nm.kernels(mod, l, f, fld, s=2)
        h = mod.rq_km - CMB; w = mod.wq_km
        near = (np.abs(h) < 300)
        ekin = mod.rho * (fld['U'] ** 2 + fld['V'] ** 2) * mod.rq ** 2 * mod.wq
        efrac = float(np.sum(ekin[near]) / np.sum(ekin))
        lay = lambda h1, h2: float(np.sum((K['rho'] * w)[(h > h1) & (h < h2)]))
        Ib, Iu391, Iu591 = lay(0, 200), lay(200, 391), lay(200, 591)
        mant = (mod.rq_km > CMB) & (mod.rq_km < MOHO)
        rr = mod.rq_km[mant]; ww = w[mant]
        sps, spp, tx = sph_deg2(cS, rr), sph_deg2(cP, rr), tx_at(rr, txm)
        kvs = K['vs'][mant] * ww; kvp = K['vp'][mant] * ww
        dS = (kvs[:, None] * (tx - sps)).sum(0)
        dTXP = (kvp[:, None] * tx).sum(0)       # P response per unit P/S ratio
        dSPP = (kvp[:, None] * spp).sum(0)
        R.append(dict(mode='%dS%d' % nl, f=f * 1e6, efrac=efrac, Ib=Ib, Iu391=Iu391, Iu591=Iu591,
                      b=Ib * L2, u391=Iu391 * L2, u591=Iu591 * L2, dS=dS, dTXP=dTXP, dSPP=dSPP,
                      B100=0.01 * lay(0, 100), B191=0.01 * lay(0, 191), B391=0.01 * lay(0, 391)))
        log('  %s f=%.3f uHz  CMB+-300km KE=%.3f  B100,191,391=%.4f %.4f %.4f' % (R[-1]['mode'], f * 1e6, efrac, R[-1]['B100'], R[-1]['B191'], R[-1]['B391']))
    return R


def slopes(R, ratio=0.5):
    res = {}
    Ds = [D[nl] for nl, _ in MODES]
    for geo in ('391', '591'):
        u = [r['u' + geo] for r in R]
        dl = [r['dS'] + ratio * r['dTXP'] - r['dSPP'] for r in R]
        b = [r['b'] for r in R]
        den = sum(u[i] @ u[i] / Ds[i] for i in TRAIN)
        s_d = sum(u[i] @ dl[i] / Ds[i] for i in TRAIN) / den
        s_b = sum(u[i] @ b[i] / Ds[i] for i in TRAIN) / den
        sl = np.mean([2 * C_LOW * ((dl[i] - s_d * u[i]) @ (b[i] - s_b * u[i])) / Ds[i] for i in TEST])
        res[geo] = float(sl)
    res['Q'] = res['591'] - res['391']
    return res


def direct_refit(R, alpha, geo, rng, ratio=0.5):
    """explicit refit with a random baseline: returns Delta(alpha) (default vs -2 bottom)."""
    Ds = [D[nl] for nl, _ in MODES]
    base = [rng.normal(0, 2, 5) for _ in R]
    mis = {}
    for low in (0.0, C_LOW):
        pred0 = [base[i] + alpha * (R[i]['dS'] + ratio * R[i]['dTXP'] - R[i]['dSPP']) + low * R[i]['b'] for i in range(5)]
        res0 = [obs2[MODES[i][0]] - pred0[i] for i in range(5)]
        u = [R[i]['u' + geo] for i in range(5)]
        s = sum(u[i] @ res0[i] / Ds[i] for i in TRAIN) / sum(u[i] @ u[i] / Ds[i] for i in TRAIN)
        mis[low] = np.mean([np.sum((res0[i] - s * u[i]) ** 2) / Ds[i] for i in TEST])
    return mis[C_LOW] - mis[0.0]


def summarize(tag, R):
    s = slopes(R)
    Q0 = INTERCEPT['raised'] - INTERCEPT['fixed']
    aQ = -Q0 / s['Q']; aR = -INTERCEPT['raised'] / s['591']; aF = -INTERCEPT['fixed'] / s['391']
    # P/S ratio giving Q=0 at alpha=0.3 (linear in ratio)
    q = lambda ratio: Q0 + 0.3 * slopes(R, ratio)['Q']
    q0, q1 = q(0.0), q(1.0)
    rat = -q0 / (q1 - q0)
    table = []
    for a in np.arange(0, 0.501, 0.05):
        df = INTERCEPT['fixed'] + a * s['391']; dr = INTERCEPT['raised'] + a * s['591']
        table.append([round(float(a), 2), df, dr, dr - df])
    log('[%s] slope fixed=%.6f raised=%.6f Q=%.6f | alpha*(Q=0)=%.4f alpha(Delta_raised=0)=%.4f alpha(Delta_fixed=0)=%.4f | Q(0.30)=%.6f Q(0.25)=%.6f | P/S ratio for Q=0 at 0.30: %.4f; Q(0.30, ratio 0.25)=%.6f'
        % (tag, s['391'], s['591'], s['Q'], aQ, aR, aF, Q0 + 0.3 * s['Q'], Q0 + 0.25 * s['Q'], rat, q(0.25)))
    return dict(slopes=s, alpha_Q0=aQ, alpha_raised0=aR, alpha_fixed0=aF, Q_030=Q0 + 0.3 * s['Q'],
                D_fixed_030=INTERCEPT['fixed'] + 0.3 * s['391'], D_raised_030=INTERCEPT['raised'] + 0.3 * s['591'],
                ratio_Q0_at_030=rat, Q_030_ratio025=q(0.25), table=table)


def ser(R):
    return [{k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in r.items()} for r in R]


cases = [('TI', dict(iso=False)), ('iso', dict(iso=True))]
if len(sys.argv) > 2 and sys.argv[2] == 'full':
    cases += [('TI_TXnearest', dict(iso=False, txm='nearest')),
              ('TI_fine', dict(iso=False, mesh={'h_far': 10.0, 'h_near': 4.0}, p=6)),
              ('iso_TXnearest', dict(iso=True, txm='nearest')),
              ('iso_fine', dict(iso=True, mesh={'h_far': 10.0, 'h_near': 4.0}, p=6))]
if len(sys.argv) > 3:
    cases = cases[:2]
rng = np.random.default_rng(1)
for tag, kw in cases:
    log('case', tag)
    R = responses(**kw)
    out[tag] = summarize(tag, R)
    out[tag]['responses'] = ser(R)
    if tag == 'TI':
        for geo in ('391', '591'):
            d = [direct_refit(R, a, geo, np.random.default_rng(7)) for a in (0.0, 0.25, 0.5)]
            d2 = [direct_refit(R, a, geo, np.random.default_rng(99)) for a in (0.0, 0.25, 0.5)]
            log('  direct refit geo %s: slope(baseline1)=%.6f slope(baseline2)=%.6f 2nd diff=%.2e analytic=%.6f'
                % (geo, (d[2] - d[0]) / 0.5, (d2[2] - d2[0]) / 0.5, d[2] - 2 * d[1] + d[0], out[tag]['slopes'][geo]))
            out[tag]['direct_refit_' + geo] = [(d[2] - d[0]) / 0.5, (d2[2] - d2[0]) / 0.5, d[2] - 2 * d[1] + d[0]]
        # negative control: velocity difference set to zero -> zero slope
        R0 = [dict(r, dS=0 * r['dS'], dTXP=0 * r['dTXP'], dSPP=0 * r['dSPP']) for r in R]
        log('  negative control (no velocity change): slopes', slopes(R0))
json.dump(out, open(sys.argv[3] if len(sys.argv) > 3 else 'vbg_result.json', 'w'), indent=1, default=float)
