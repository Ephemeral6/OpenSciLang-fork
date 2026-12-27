"""Near-wall streamwise-variance peak of channel DNS vs Rome pipe DNS, same peak rule.

Usage:
  python -I tl_chan.py predict DATA OUT   # reads only LM 550/1000/2000, writes OUT/predictions_chan.json
  python -I tl_chan.py analyze DATA OUT   # everything else, prints the log

DATA holds the public files under their original names (see FILES below).
Peak rule (same as record 36cb): grid maximum of <u'u'>+ in 5<=y+<=40, then exact
parabola in y+ through it and its two neighbours, vertex = (y_p, P).
Wall coefficient D = lim <u'u'>+/y+^2 (= eps_x,w^+ of Chen & Sreenivasan).
"""
import hashlib, json, os, sys
import numpy as np

LM = {'LM550': ('0550', 543.496), 'LM1000': ('1000', 1000.512), 'LM2000': ('2000', 1994.756),
      'LM5200': ('5200', 5185.897)}
LM180 = ('0180', 182.088)
BPO = {'BPO180': ('180', 183.085), 'BPO550': ('550', 549.916), 'BPO1000': ('1000', 998.741),
       'BPO2000': ('2000', 2021.573), 'BPO4000': ('4000', 4107.441)}
PIPE = {'B': ('500', 495.6, 192.9), 'C': ('1140', 1132.2, 50.4), 'D': ('2000', 1972.0, 45.1),
        'E': ('3000', 3026.8, 26.9), 'F': ('6000', 6006.4, 18.2), 'G': ('12000', 12054.5, 6.99)}
HOY_RE = 10049.0


def sha(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def numrows(path, ncol=None):
    rows = []
    for line in open(path, encoding='latin-1'):
        t = line.split()
        if not t or line.lstrip()[0] in '%#*':
            continue
        try:
            v = [float(x) for x in t]
        except ValueError:
            continue
        if ncol is None or len(v) == ncol:
            rows.append(v)
    return np.array(rows)


def peak(yp, uu, lo=5.0, hi=40.0):
    idx = np.where((yp >= lo) & (yp <= hi))[0]
    k = idx[np.argmax(uu[idx])]
    assert k != idx[0] and k != idx[-1], 'peak at window edge'
    x, f = yp[k - 1:k + 2], uu[k - 1:k + 2]
    a, b, c = np.polyfit(x, f, 2)
    assert a < 0
    xv = -b / (2 * a)
    return dict(P=float(c - b * b / (4 * a)), yp=float(xv), Pgrid=float(uu[k]), ygrid=float(yp[k]))


def wallD(yp, uu, ymax=None, n=None):
    m = yp > 1e-8  # LM180 lists the wall point as y+=2e-14
    y, u = yp[m], uu[m]
    if ymax is not None:
        s = y <= ymax
    else:
        s = np.arange(len(y)) < n
    y, u = y[s], u[s]
    c = np.polyfit(y, u / y**2, 1) if len(y) >= 2 else [0.0, (u / y**2)[0]]
    return float(c[1]), int(len(y))


def load_lm(data, code):
    f = os.path.join(data, f'LM_Channel_{code}_vel_fluc_prof.dat')
    a = numrows(f, 9)
    return a[:, 1], a[:, 2], f


def lm_extra(data, code, yp_peak):
    fs = os.path.join(data, f'LM_Channel_{code}_vel_fluc_stdev.dat')
    s = numrows(fs, 9)
    sd = float(np.interp(yp_peak, s[:, 1], s[:, 2]))
    fb = os.path.join(data, f'LM_Channel_{code}_RSTE_uu_prof.dat')
    b = numrows(fb, 9)
    assert abs(b[0, 1]) < 1e-10
    return sd, float(b[0, 7]) / 2, float(b[0, 4]) / 2, [fs, fb]


def fit_lin(x, y, w=None):
    A = np.vstack([np.ones_like(x), x]).T
    W = np.ones_like(y) if w is None else w
    Aw, yw = A * np.sqrt(W)[:, None], y * np.sqrt(W)
    c, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
    cov = np.linalg.inv(Aw.T @ Aw)
    chi2 = float(np.sum(W * (y - A @ c) ** 2))
    return c, cov, chi2


def g4(re):
    return np.asarray(re, float) ** -0.25


def cs21(re):
    return 11.5 - 19.32 * g4(re)


def predict(data, out):
    names = ['LM550', 'LM1000', 'LM2000']
    re = np.array([LM[n][1] for n in names])
    P, files = [], {}
    for n in names:
        yp, uu, f = load_lm(data, LM[n][0])
        P.append(peak(yp, uu)['P'])
        files[os.path.basename(f)] = sha(f)
    P = np.array(P)
    cl, _, _ = fit_lin(np.log(re), P)
    cq, _, _ = fit_lin(-g4(re), P)
    tgt = {'LM5200': 5185.897, 'HOY10000': HOY_RE, 'Re24000': 24000.0}
    pred = {k: {'log': float(cl[0] + cl[1] * np.log(r)), 'quarter': float(cq[0] + cq[1] * -g4(r)),
                'CS21': float(cs21(r))} for k, r in tgt.items()}
    res = dict(note='fit on LM550/LM1000/LM2000 only, unweighted; quarter: P=c-d*Re^-1/4',
               fit_peaks=dict(zip(names, P.tolist())), log=dict(a=cl[0], b=cl[1]),
               quarter=dict(c=cq[0], d=cq[1]), predictions=pred, files=files)
    os.makedirs(out, exist_ok=True)
    p = os.path.join(out, 'predictions_chan.json')
    json.dump(res, open(p, 'w'), indent=1)
    print(json.dumps(res, indent=1))
    print('sha256', sha(p))


def analyze(data, out):
    sh = {}
    rows = {}
    print('== 1. Peaks and wall coefficient D (P = peak <u\'u\'>+, 3-point parabola in y+, window 5-40)')
    print(f"{'case':9s} {'Re_tau':>9s} {'P':>8s} {'y_p':>6s} {'Pgrid':>8s} {'D_fit.5':>8s}(n) {'D_fit1':>8s}(n)"
          f" {'D_3pt':>8s} {'D_ref':>8s} {'ref':>10s} {'P/D_ref':>8s}")
    # LM
    for n, (code, re) in [('LM180', LM180)] + list(LM.items()):
        yp, uu, f = load_lm(data, code)
        pk = peak(yp, uu)
        sd, Dd, Dv, fx = lm_extra(data, code, pk['yp'])
        for ff in [f] + fx:
            sh[os.path.basename(ff)] = sha(ff)
        rows[n] = dict(re=re, src='LM', sdP=sd, Dref=Dd, Dvisc=Dv, ref='RSTE eps/2', **pk)
        rows[n]['D05'], rows[n]['n05'] = wallD(yp, uu, ymax=0.5)
        rows[n]['D1'], rows[n]['n1'] = wallD(yp, uu, ymax=1.0)
        rows[n]['D3'], _ = wallD(yp, uu, n=3)
    # BPO (r.m.s. -> variance); D_ref from (omega_z')^2 extrapolated to the wall
    for n, (code, re) in BPO.items():
        f = os.path.join(data, f'chann{code}.dat')
        a = numrows(f, 10)
        sh[os.path.basename(f)] = sha(f)
        yp, uu = a[:, 1], a[:, 3] ** 2
        pk = peak(yp, uu)
        oz2 = a[:3, 8] ** 2
        c = np.polyfit(a[:3, 1], oz2, 1)
        rows[n] = dict(re=re, src='BPO', Dref=float(c[1]), ref='omz\'^2 wall', **pk)
        rows[n]['D05'], rows[n]['n05'] = wallD(yp, uu, ymax=0.5)
        rows[n]['D1'], rows[n]['n1'] = wallD(yp, uu, ymax=1.0)
        rows[n]['D3'], _ = wallD(yp, uu, n=3)
    # Hoyas et al. Re_tau=10049
    f = os.path.join(data, 'P10k.txt')
    fb = os.path.join(data, 'P10k.uu.txt')
    a, b = numrows(f, 8), numrows(fb, 8)
    sh['P10k.txt'], sh['P10k.uu.txt'] = sha(f), sha(fb)
    yp, uu = a[:, 1], a[:, 3] ** 2
    pk = peak(yp, uu)
    assert b[0, 1] == 0.0
    rows['HOY10000'] = dict(re=HOY_RE, src='HOY', Dref=-float(b[0, 2]) / 2, Dvisc=float(b[0, 7]) / 2,
                            ref='uu eps/2', **pk)
    rows['HOY10000']['D05'], rows['HOY10000']['n05'] = wallD(yp, uu, ymax=0.5)
    rows['HOY10000']['D1'], rows['HOY10000']['n1'] = wallD(yp, uu, ymax=1.0)
    rows['HOY10000']['D3'], _ = wallD(yp, uu, n=3)
    # Rome pipe B-G (positive control vs 36cb / 98f4)
    fp = os.path.join(data, 'flowprop_2025.dat')
    fpr = np.array([[float(t) if t != '-' else np.nan for t in line.split()]
                    for line in open(fp, encoding='latin-1') if line.strip() and line.lstrip()[0] != '#'])
    sh['flowprop_2025.dat'] = sha(fp)
    fp_idx = {'B': 0, 'C': 1, 'D': 5, 'E': 6, 'F': 7, 'G': 8}
    for n, (code, re, T) in PIPE.items():
        f = os.path.join(data, f'Pipe_profiles_Retau{code}.dat')
        a = numrows(f, 8)
        sh[os.path.basename(f)] = sha(f)
        yp, uu = a[:, 0], a[:, 3]
        pk = peak(yp, uu)
        rows[n] = dict(re=re, src='pipe', T=T, Dref=float(fpr[fp_idx[n], 11]), ref='flowprop c12', **pk)
        rows[n]['D05'], rows[n]['n05'] = wallD(yp, uu, ymax=0.5)
        rows[n]['D1'], rows[n]['n1'] = wallD(yp, uu, ymax=1.0)
        rows[n]['D3'], _ = wallD(yp, uu, n=3)
    for n, r in rows.items():
        print(f"{n:9s} {r['re']:9.1f} {r['P']:8.5f} {r['yp']:6.2f} {r['Pgrid']:8.5f} {r['D05']:8.5f}({r['n05']})"
              f" {r['D1']:8.5f}({r['n1']}) {r['D3']:8.5f} {r['Dref']:8.5f} {r['ref']:>10s} {r['P'] / r['Dref']:8.3f}")
    print('LM: statistical s.d. of <u\'u\'>+ at y_p (vel_fluc_stdev), and viscous-transport/2 at wall:')
    for n in ['LM180'] + list(LM):
        print(f"  {n:7s} sd={rows[n]['sdP']:.4f}  Dvisc={rows[n]['Dvisc']:.5f}  D05/Dref-1={rows[n]['D05'] / rows[n]['Dref'] - 1:+.4f}")
    print(f"  HOY10000 Dvisc={rows['HOY10000']['Dvisc']:.5f}  D1/Dref-1={rows['HOY10000']['D1'] / rows['HOY10000']['Dref'] - 1:+.4f}")
    print('pipe: D05 vs flowprop column 12 (d2<uz2>/dy2 at wall), ratio c12/D05:')
    for n in PIPE:
        print(f"  {n} D05={rows[n]['D05']:.5f} c12={rows[n]['Dref']:.5f} ratio={rows[n]['Dref'] / rows[n]['D05']:.4f}")

    # alpha_eff with a common D definition: channels use budget/vorticity D, pipe uses D05 (as 98f4)
    print('\n== 2. alpha_eff = P/D and residual vs CS21 = 11.5 - 19.32 Re^-1/4')
    print(f"{'case':9s} {'Re_tau':>9s} {'P':>8s} {'D_used':>8s} {'alpha':>7s} {'CS-eps':>8s} {'D/CSeps-1':>9s} {'P-CS21':>8s}")
    for n, r in rows.items():
        Du = r['D05'] if r['src'] == 'pipe' else r['Dref']
        r['Du'] = Du
        ce = 0.25 - 0.42 * r['re'] ** -0.25
        r['res'] = r['P'] - float(cs21(r['re']))
        print(f"{n:9s} {r['re']:9.1f} {r['P']:8.5f} {Du:8.5f} {r['P'] / Du:7.3f} {ce:8.5f} {Du / ce - 1:+9.4f} {r['res']:+8.4f}")

    # channel minus pipe at matched Re_tau: pipe residual interpolated linearly in ln Re between neighbours
    print('\n== 3. Channel minus pipe at matched Re_tau')
    pn = list(PIPE)
    pre = np.array([rows[n]['re'] for n in pn])
    pP = np.array([rows[n]['P'] for n in pn])
    pres = pP - cs21(pre)
    print(f"{'case':9s} {'Re':>8s} {'dP(lin lnRe)':>12s} {'dP(CS-resid)':>12s} {'dP(loc g4)':>11s}")
    for n, r in rows.items():
        if r['src'] == 'pipe' or not (pre[0] <= r['re'] <= pre[-1]):
            continue
        x = np.log(r['re'])
        P1 = np.interp(x, np.log(pre), pP)
        P2 = float(cs21(r['re'])) + np.interp(x, np.log(pre), pres)
        j = np.searchsorted(pre, r['re'])
        i = j - 1
        P3 = pP[i] + (pP[j] - pP[i]) * (g4(pre[i]) - g4(r['re'])) / (g4(pre[i]) - g4(pre[j]))
        r['dP'] = (r['P'] - P1, r['P'] - P2, r['P'] - P3)
        print(f"{n:9s} {r['re']:8.1f} {r['dP'][0]:+12.4f} {r['dP'][1]:+12.4f} {r['dP'][2]:+11.4f}")
    # BPO4000 header: u_tau re-based on the wall gradient (Re_tau 4078.9 -> 4107.4). Undo it as a sensitivity test.
    r = rows['BPO4000']
    re_old = 4078.9
    P_old = r['P'] * (r['re'] / re_old) ** 2
    Ppipe = np.interp(np.log(re_old), np.log(pre), pP)
    print(f"BPO4000 with earlier u_tau (Re_tau {re_old}): P={P_old:.4f}, P-CS21={P_old - float(cs21(re_old)):+.4f},"
          f" minus pipe (lin lnRe) {P_old - Ppipe:+.4f}")
    print('peak position: channel y_p minus pipe y_p (lin in lnRe):')
    pyp = np.array([rows[n]['yp'] for n in pn])
    for n, r in rows.items():
        if r['src'] != 'pipe' and pre[0] <= r['re'] <= pre[-1]:
            print(f"  {n:9s} {r['yp'] - np.interp(np.log(r['re']), np.log(pre), pyp):+.3f}")

    # growth: fits on Re_tau >= ~1000
    print('\n== 4. Growth fits, Re_tau >= ~1000, unweighted (P = c - d Re^-1/4 ; P = a + b ln Re)')
    sets = {'pipe C-G': ['C', 'D', 'E', 'F', 'G'],
            'LM1000-5200': ['LM1000', 'LM2000', 'LM5200'],
            'LM1000-5200+HOY': ['LM1000', 'LM2000', 'LM5200', 'HOY10000'],
            'BPO1000-4000': ['BPO1000', 'BPO2000', 'BPO4000'],
            'LM550-5200+HOY': ['LM550', 'LM1000', 'LM2000', 'LM5200', 'HOY10000']}
    for k, s in sets.items():
        re = np.array([rows[n]['re'] for n in s])
        P = np.array([rows[n]['P'] for n in s])
        cq, covq, chq = fit_lin(-g4(re), P)
        cl, covl, chl = fit_lin(np.log(re), P)
        yg = P + 19.32 * g4(re)  # gamma fixed 19.32: only the intercept is fitted
        cg, chg = [float(np.mean(yg))], float(np.sum((yg - np.mean(yg)) ** 2))
        dof = len(s) - 2
        sq = np.sqrt(chq / dof) if dof else 0
        sl = np.sqrt(chl / dof) if dof else 0
        print(f"{k:18s} d={cq[1]:7.3f}  c={cq[0]:7.4f}  rms={np.sqrt(chq / len(s)):.4f} | b={cl[1]:6.4f} a={cl[0]:6.4f}"
              f" rms={np.sqrt(chl / len(s)):.4f} | gamma=19.32: Phi_inf={cg[0]:.4f} rms={np.sqrt(chg / len(s)):.4f}")
    print('adjacent-pair local coefficients d_loc=(Pj-Pi)/(Re_i^-1/4-Re_j^-1/4) and b_loc=(Pj-Pi)/ln(Re_j/Re_i):')
    for s in [['LM180', 'LM550', 'LM1000', 'LM2000', 'LM5200', 'HOY10000'],
              ['BPO180', 'BPO550', 'BPO1000', 'BPO2000', 'BPO4000'], pn]:
        for i, j in zip(s[:-1], s[1:]):
            ri, rj = rows[i]['re'], rows[j]['re']
            dP = rows[j]['P'] - rows[i]['P']
            print(f"  {i:8s}->{j:9s} d_loc={dP / (g4(ri) - g4(rj)):7.3f}  b_loc={dP / np.log(rj / ri):6.4f}")

    # hold-out check against the saved predictions
    print('\n== 5. Hold-out: predictions saved by `predict` (LM550/1000/2000 only)')
    pj = os.path.join(out, 'predictions_chan.json')
    pr = json.load(open(pj))
    print('predictions file sha256', sha(pj))
    for k in ['LM5200', 'HOY10000']:
        obs = rows[k]['P']
        p = pr['predictions'][k]
        print(f"  {k:9s} obs={obs:.4f}  " + '  '.join(f"{m}: pred={p[m]:.4f} obs-pred={obs - p[m]:+.4f}"
                                                   for m in ['log', 'quarter', 'CS21']))
    p = pr['predictions']['Re24000']
    print(f"  Re=24000 predictions: log {p['log']:.4f}, quarter {p['quarter']:.4f}, gap {p['log'] - p['quarter']:.4f}")

    # LM statistical errors: weighted fits and propagated hold-out uncertainty (sampling only)
    print('\n== 5b. LM with statistical s.d. from vel_fluc_stdev (sampling error only, no grid/code error)')
    for s in [['LM1000', 'LM2000', 'LM5200'], ['LM550', 'LM1000', 'LM2000', 'LM5200']]:
        re = np.array([rows[n]['re'] for n in s])
        P = np.array([rows[n]['P'] for n in s])
        sd = np.array([rows[n]['sdP'] for n in s])
        cq, covq, chq = fit_lin(-g4(re), P, 1 / sd**2)
        cl, covl, chl = fit_lin(np.log(re), P, 1 / sd**2)
        dof = len(s) - 2
        print(f"  {'+'.join(s)}: d={cq[1]:.3f}+-{np.sqrt(covq[1, 1]):.3f} chi2={chq:.2f}/{dof} "
              f"(19.32 is {(19.32 - cq[1]) / np.sqrt(covq[1, 1]):.1f} sd away) | b={cl[1]:.4f}+-{np.sqrt(covl[1, 1]):.4f} chi2={chl:.2f}/{dof}")
    s = ['LM550', 'LM1000', 'LM2000']
    re = np.array([rows[n]['re'] for n in s])
    sd = np.array([rows[n]['sdP'] for n in s])
    for name, xf in [('log', np.log), ('quarter', lambda r: -g4(r))]:
        X = np.vstack([np.ones(3), xf(re)]).T
        L = np.linalg.pinv(X)  # unweighted LS operator, as in `predict`
        x5 = np.array([1, xf(5185.897)])
        v = x5 @ L
        sp = np.sqrt(np.sum((v * sd) ** 2))
        print(f"  hold-out LM5200 [{name}]: s.d. of prediction from LM550-2000 sampling {sp:.4f}; "
              f"combined with LM5200 s.d. {np.hypot(sp, rows['LM5200']['sdP']):.4f}")

    # controls
    print('\n== 6. Controls')
    yy = np.linspace(0.5, 60, 400)
    prof = 9.0 * np.exp(-((np.log(yy) - np.log(15.0)) / 0.9) ** 2)
    pk = peak(yy, prof)
    print(f"  synthetic lognormal bump, true peak 9 at y+=15: P={pk['P']:.5f} y_p={pk['yp']:.3f}")
    ys = np.array([0.05, 0.1, 0.2, 0.3, 0.45, 0.7, 0.95])
    D, nn = wallD(ys, 0.2 * ys**2 - 0.03 * ys**3, ymax=0.5)
    print(f"  synthetic uu=0.2y^2-0.03y^3: D05={D:.6f} (true 0.2, n={nn})")
    re = np.array([1000., 2000., 5000., 10000.])
    c, _, _ = fit_lin(-g4(re), cs21(re))
    print(f"  noise-free CS21 data recovered: c={c[0]:.6f} d={c[1]:.6f}")
    print(f"  pipe P vs 36cb (B..G 7.423427 7.972776 8.386721 8.699682 9.092026 9.404006):",
          ' '.join(f"{rows[n]['P']:.6f}" for n in pn))
    print('\n== SHA-256 of inputs')
    for k in sorted(sh):
        print(f'  {sh[k]}  {k}')
    json.dump({n: {k: v for k, v in r.items()} for n, r in rows.items()},
              open(os.path.join(out, 'peaks_chan_pipe.json'), 'w'), indent=1, default=float)


if __name__ == '__main__':
    cmd, data, out = sys.argv[1:4]
    {'predict': predict, 'analyze': analyze}[cmd](data, out)
