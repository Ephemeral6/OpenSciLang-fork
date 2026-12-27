# Velocity-background crossover for the stoneley-depth holdout test.
# usage: vbg.py kernels.json cst-coef.dat SP12RTS..ES.sph SP12RTS..EP.sph TX2011.nc B2_sublayers.json [out.json]
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, netCDF4, models as Md

kj, cstf, ESf, EPf, TXf, Bf = sys.argv[1:7]
outf = sys.argv[7] if len(sys.argv) > 7 else None
K = json.load(open(kj))
TRAIN = ['1S12', '2S16', '2S17']; TEST = ['2S25', '3S26']; ALL = TRAIN + TEST
NL = {'1S12': (1, 12), '2S16': (2, 16), '2S17': (2, 17), '2S25': (2, 25), '3S26': (3, 26)}

# ---- observations (degree 2 only) ----
lines = [l for l in open(cstf).read().split('\n')]
obs = {}; i = 0
while i < len(lines):
    p = lines[i].split()
    if len(p) == 2 and all(t.lstrip('-').isdigit() for t in p):
        n, l = map(int, p); vals = [float(t) for t in lines[i + 1].split()]; errs = [float(t) for t in lines[i + 2].split()]
        obs[(n, l)] = (np.array(vals), np.array(errs)); i += 3
    else:
        i += 1
o = {m: obs[NL[m]][0] for m in ALL}
for m in ALL: assert len(o[m]) == 5
D = {m: float(o[m] @ o[m]) for m in ALL}

# ---- velocity models projected to degree 2 at kernel radii ----
def deg2_sp(path, r):
    lmax, rows = Md.sp12_radial(path, r)
    a = rows[:, 4:9]   # a20, a21, b21, a22, b22
    return np.stack([a[:, 0], a[:, 1] / 2, -a[:, 2] / 2, a[:, 3] / 2, -a[:, 4] / 2], axis=1)  # real5 of (a - ib)/2

ds = netCDF4.Dataset(TXf); dep = np.array(ds['depth'][:], float)
lat = np.array(ds['latitude'][:], float); lon = np.array(ds['longitude'][:], float)
dvs = np.array(ds['dvs'][:], float) / 100.0
LA, LO = np.meshgrid(lat, lon, indexing='ij')
cw = np.radians(2.0) * (np.sin(np.radians(LA + 1)) - np.sin(np.radians(LA - 1)))
tx2 = np.array([Md.real5(Md.project(dvs[j], LA, LO, cw, 2)) for j in range(len(dep))])  # (ndep, 5)
tx0 = np.array([np.sum(dvs[j] * cw) / np.sum(cw) for j in range(len(dep))])

def deg2_tx(r):
    d = 6371.0 - np.asarray(r)
    return np.stack([np.interp(d, dep, tx2[:, c]) for c in range(5)], axis=1)

# ---- velocity responses per mode (5 real components, micro Hz) ----
resp = {}
for m in ALL:
    r = np.array(K[m]['r_km']); w = np.array(K[m]['w_m']); Kb = np.array(K[m]['Kb2']); Ka = np.array(K[m]['Ka2'])
    SPS = deg2_sp(ESf, r); SPP = deg2_sp(EPf, r); TXS = deg2_tx(r)
    I = lambda Kx, F: (Kx * w) @ F
    resp[m] = {'S_TX': I(Kb, TXS), 'S_SP': I(Kb, SPS), 'P_TXunit': I(Ka, TXS), 'P_SP': I(Ka, SPP)}

def delta(m, ratio=0.5):
    R = resp[m]
    return (R['S_TX'] - R['S_SP']) + (ratio * R['P_TXunit'] - R['P_SP'])

# ---- density responses: mask L at 2850 km and B sublayers ----
lmax, rows = Md.sp12_radial(ESf, [6371 - 2850.0])
G2, G2o, G2w = Md.cellgrid(2.0)
v = Md.grid_eval(lmax, rows[0], G2, G2o)
L = v * (v < -0.001)
L2 = Md.real5(Md.project(L, G2, G2o, G2w, 2))            # fraction units
Bj = json.load(open(Bf))
EDGES = [0, 100, 191, 200, 391, 491, 582, 591]
def Bint(m, a, b):
    sub = Bj[m]['B2_mine']
    return 100.0 * sum(sub[i] for i in range(7) if EDGES[i] >= a and EDGES[i + 1] <= b)  # per unit fraction
def dens(m, a, b): return Bint(m, a, b) * L2

# ---- holdout machinery ----
def fitP(vec, kup):
    """project a perturbation through the training refit: returns test-residual change for unit vec"""
    num = sum(kup[m] @ vec[m] / D[m] for m in TRAIN); den = sum(kup[m] @ kup[m] / D[m] for m in TRAIN)
    beta = num / den
    return {m: vec[m] - beta * kup[m] for m in ALL}, beta

def geometry(d, u):
    kup = {m: dens(m, d, u) for m in ALL}; blow = {m: dens(m, 0, d) for m in ALL}
    return kup, blow

def slope_terms(d, u, dvec, c=-2.3):
    kup, blow = geometry(d, u)
    Pb, bb = fitP(blow, kup); Pd, bd = fitP(dvec, kup)
    # Delta(alpha) = Delta(0) + alpha * s ;  r_test = r0 - alpha*Pd - c*Pb
    s = np.mean([2 * c * (Pd[m] @ Pb[m]) / D[m] for m in TEST])
    quad = np.mean([c * c * (Pb[m] @ Pb[m]) / D[m] for m in TEST])
    return s, quad, -c * bb

def misfit_direct(a, alpha, dvec, d, u, Rlow):
    """direct numerical refit for an arbitrary baseline a (positive control of linearity)"""
    kup, blow = geometry(d, u)
    base = {m: a[m] + alpha * dvec[m] + (Rlow - 0.3) * blow[m] for m in ALL}
    num = sum(kup[m] @ (o[m] - base[m]) / D[m] for m in TRAIN); den = sum(kup[m] @ kup[m] / D[m] for m in TRAIN)
    x = num / den
    return np.mean([np.sum((o[m] - base[m] - x * kup[m])**2) / D[m] for m in TEST]), x + 0.3

out = {}
dv = {m: delta(m) for m in ALL}
print('degree-2 L (fraction):', np.round(L2, 6))
print('TX2011 global mean dlnVs at 2850 km (%):', round(float(np.interp(2850, dep, tx0)) * 100, 4))
for m in ALL:
    print(m, 'f', round(K[m]['f'], 3), 'delta(alpha=1, P/S=0.5)', np.round(dv[m], 4),
          '| S part', np.round(resp[m]['S_TX'] - resp[m]['S_SP'], 4))
# R_LL shifts (independent of baseline): compare with stoneley-depth table
for d, u in [(100, 391), (100, 491), (191, 391), (191, 582), (200, 391), (200, 591)]:
    s, quad, shift = slope_terms(d, u, dv)
    out[f'{d}/{u}'] = {'slope': s, 'quad': quad, 'R_LL_shift': shift}
    print(f'd/u {d}/{u}: R_LL shift default->heavy {shift:.4f}; dDelta/dalpha {s:.6f}; c^2|Pb|^2 term {quad:.6f}')
json.dump({'geom': out, 'delta': {m: dv[m].tolist() for m in ALL}, 'L2': L2.tolist(), 'D': D,
           'resp': {m: {k: v.tolist() for k, v in resp[m].items()} for m in ALL}}, open(outf or 'vbg_out.json', 'w'), indent=1)

# linearity / baseline-independence control
rng = np.random.default_rng(0)
for trial in range(2):
    a = {m: rng.normal(0, 3, 5) for m in ALL}
    vals = []
    for al in (0.0, 0.25, 0.5):
        f0 = misfit_direct(a, al, dv, 200, 391, 0.3)[0]; f1 = misfit_direct(a, al, dv, 200, 391, -2.0)[0]
        vals.append(f1 - f0)
    print('random baseline', trial, 'Delta(0,.25,.5)=', np.round(vals, 6), 'second difference', vals[0] - 2 * vals[1] + vals[2],
          'slope', (vals[2] - vals[0]) / 0.5)

# ---- crossover tables (intercepts at alpha=0 taken from published records; slopes from this run) ----
INTER = {'stoneley-depth': (-0.001991, 0.003781), 'gavinnull-0687': (-0.002045, 0.003719)}
def Qslope(dvec):
    sf = slope_terms(200, 391, dvec)[0]; sr = slope_terms(200, 591, dvec)[0]
    return sf, sr, sr - sf
sf, sr, sq = Qslope(dv)
print(f'\nslopes: fixed {sf:.6f}, raised {sr:.6f}, Q {sq:.6f}   (stoneley-depth README: Q slope -0.02336651)')
summary = {'slope_fixed': sf, 'slope_raised': sr, 'slope_Q': sq}
for src, (df0, dr0) in INTER.items():
    q0 = dr0 - df0
    aQ = -q0 / sq; aR = -dr0 / sr; aF = -df0 / sf
    print(f'[{src}] Q(0)={q0:.6f}: Q=0 at alpha={aQ:.4f} (orig 0.24700); raised Delta=0 at {aR:.4f} (orig 0.08041); fixed Delta=0 at {aF:.4f}')
    # P/S ratio at alpha=0.3
    s_r = {}
    for ratio in (0.0, 0.5):
        s_r[ratio] = Qslope({m: delta(m, ratio) for m in ALL})[2]
    # Q(0.3, ratio) = q0 + 0.3*(s0 + ratio*(s05-s0)/0.5)
    a_ = s_r[0.0]; b_ = (s_r[0.5] - s_r[0.0]) / 0.5
    rstar = (-q0 / 0.3 - a_) / b_
    print(f'   alpha=0.30: Q={q0+0.3*sq:.6f} (orig -0.001238), Delta_fixed={df0+0.3*sf:.6f} (orig -0.009086), Delta_raised={dr0+0.3*sr:.6f} (orig -0.010325); P/S ratio for Q=0: {rstar:.4f} (orig 0.32806); Q(0.3, ratio 0.25)={q0+0.3*(a_+0.25*b_):.6f} (orig +0.000562)')
    summary[src] = {'alpha_Q0': aQ, 'alpha_raised0': aR, 'alpha_fixed0': aF, 'ratio_star_at_0.3': rstar,
                    'table': [[round(al, 2), df0 + al * sf, dr0 + al * sr, q0 + al * sq] for al in np.arange(0, 0.501, 0.05)]}
    print('   alpha  Delta_fixed  Delta_raised  Q')
    for row in summary[src]['table']: print('   %.2f  %+.6f  %+.6f  %+.6f' % tuple(row))

# ---- negative controls (error injection) ----
def conj5(v): return v * np.array([1, 1, -1, 1, -1])
neg = {}
neg['velocity coefficients conjugated'] = Qslope({m: (resp[m]['S_TX'] - resp[m]['S_SP']) * 0 + conj5(delta(m)) for m in ALL})[2]
# TX depth axis reversed
txr = tx2[::-1].copy()
def deg2_txr(r):
    d = 6371.0 - np.asarray(r); return np.stack([np.interp(d, dep, txr[:, c]) for c in range(5)], axis=1)
dvr = {}
for m in ALL:
    r = np.array(K[m]['r_km']); w = np.array(K[m]['w_m']); Kb = np.array(K[m]['Kb2']); Ka = np.array(K[m]['Ka2'])
    T = deg2_txr(r); dvr[m] = (Kb * w) @ T - resp[m]['S_SP'] + 0.5 * (Ka * w) @ T - resp[m]['P_SP']
neg['TX2011 depth axis reversed'] = Qslope(dvr)[2]
dsw = {}
for m in ALL:
    r = np.array(K[m]['r_km']); w = np.array(K[m]['w_m']); Kb = np.array(K[m]['Kb2']); Ka = np.array(K[m]['Ka2'])
    SPS = deg2_sp(ESf, r); SPP = deg2_sp(EPf, r); TXS = deg2_tx(r)
    dsw[m] = (Ka * w) @ (TXS - SPS) + (Kb * w) @ (0.5 * TXS - SPP)
neg['S and P kernels swapped'] = Qslope(dsw)[2]
q0 = INTER['stoneley-depth'][1] - INTER['stoneley-depth'][0]
for k_, v_ in neg.items():
    print(f'NEG {k_}: Q slope {v_:.6f} -> Q=0 at alpha {(-q0 / v_) if v_ != 0 else float("nan"):.4f}')
# demeaned mask -> R_LL shift
Ld = (v - np.sum(v * G2w) / np.sum(G2w)); Ld = Ld * (Ld < -0.001)
L2d = Md.real5(Md.project(Ld, G2, G2o, G2w, 2))
L2_save = L2.copy(); L2[:] = L2d
print('NEG demeaned-before-threshold mask: R_LL shift 200/391 =', round(slope_terms(200, 391, dv)[2], 4), '(orig table 0.815); 200/591 =', round(slope_terms(200, 591, dv)[2], 4), '; Q slope', round(Qslope(dv)[2], 6))
L2[:] = L2_save
summary['negative'] = neg
# depth decomposition of the Q slope (which part of the mantle drives it)
for lo_, hi_ in [(0, 1000), (1000, 2000), (2000, 2600), (2600, 2891)]:
    dpart = {}
    for m in ALL:
        r = np.array(K[m]['r_km']); w = np.array(K[m]['w_m']); Kb = np.array(K[m]['Kb2']); Ka = np.array(K[m]['Ka2'])
        sel = ((6371 - r) >= lo_) & ((6371 - r) < hi_)
        SPS = deg2_sp(ESf, r); SPP = deg2_sp(EPf, r); TXS = deg2_tx(r)
        dpart[m] = ((Kb * w * sel) @ (TXS - SPS) + (Ka * w * sel) @ (0.5 * TXS - SPP))
    print(f'depth {lo_}-{hi_} km: Q slope part {Qslope(dpart)[2]:.6f}')
json.dump(summary, open((outf or 'vbg_out.json').replace('.json', '_summary.json'), 'w'), indent=1)
