"""Per-pair eta of the El-Badry et al. (2021) parallax-consistency cut and its effect on the
Newtonian projection-only u distribution (see criteria.md).
Usage: python apply.py CAT.npz PAIRS_CSV OUTPREFIX KERNEL1.npz [KERNEL2.npz ...]
PAIRS_CSV = pairs.csv attached to record wide-high-acc (only source_id1, source_id2, bin_au are read).
"""
import sys, csv, json
import numpy as np
from scipy.special import ndtr, erf

PC_AU = 206264.806247
SBINS = [(250, 500), (500, 1000), (1000, 1500), (2000, 5000), (5000, 10000),
         (10000, 20000), (20000, 30000), (30000, 50000)]
ETA_T = [0.5, 1.0, 1.4, 3.0]


def f_infl(G):
    """El-Badry et al. 2021 Eq. 16 parallax-error inflation factor (7 < G < 21, ruwe < 1.4)."""
    G = np.clip(G, 7, 21)
    return 0.21*np.exp(-(G - 12.65)**2/0.90**2) + 1.141 + 0.0040*G - 0.00062*G**2


def retain(x, eta, b, rho):
    return ndtr((b - eta*x)/rho) - ndtr((-b - eta*x)/rho)


class Kernel:
    def __init__(self, path):
        z = np.load(path)
        self.H, XE, UE = z['H'], z['XE'], z['UE']
        self.xc = np.concatenate([[XE[1]/2], np.sqrt(XE[1:-1]*XE[2:])])
        self.XE, self.UE = XE, UE
        self.Hx = self.H.sum(1); self.Hu = self.H.sum(0)
        self.name = path.split('/')[-1].replace('.npz', '')

    def stats_u(self, hu):
        c = np.cumsum(hu)/hu.sum()
        i1 = np.searchsorted(self.UE, 1.0 - 1e-9); i12 = np.searchsorted(self.UE, 1.2 - 1e-9)
        med = np.interp(0.5, c, self.UE[1:])
        return dict(P1=1 - c[i1 - 1], P12=1 - c[i12 - 1], med=med)

    def med_x(self, hx):
        c = np.cumsum(hx)/hx.sum()
        return float(np.interp(0.5, c, self.XE[1:]))

    def predict(self, eta, b, rho, chunk=20000):
        """Mean of per-pair conditional distributions; returns stats and mean retention."""
        Om = np.zeros_like(self.Hx); rr = 0.0
        tot = self.Hx.sum()
        for k in range(0, len(eta), chunk):
            e, bb, r = eta[k:k+chunk, None], b[k:k+chunk, None], rho[k:k+chunk, None]
            w = retain(self.xc[None, :], e, bb, r)
            nrm = w @ self.Hx
            Om += (w/nrm[:, None]).sum(0)
            w0 = erf(bb[:, 0]/(r[:, 0]*np.sqrt(2)))
            rr += (nrm/tot/w0).sum()
        n = len(eta)
        hu = (Om/n) @ self.H
        st = self.stats_u(hu); base = self.stats_u(self.Hu)
        return dict(N=n, retain_rel=rr/n,
                    P1=st['P1'], P1_base=base['P1'], dP1=st['P1']/base['P1'] - 1,
                    P12=st['P12'], P12_base=base['P12'], dP12=st['P12']/base['P12'] - 1,
                    med=st['med'], med_base=base['med'],
                    medx=self.med_x(Om/n*self.Hx), medx_base=self.med_x(self.Hx))


def main():
    cat, pairs_csv, outp, kpaths = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
    z = np.load(cat); c = {k: z[k] for k in z.files}
    out = {}
    p1, p2, e1, e2 = c['parallax1'], c['parallax2'], c['parallax_error1'], c['parallax_error2']
    th = c['pairdistance']*3600.0
    sig = np.hypot(e1, e2)
    b = np.where(th > 4, 3.0, 6.0)
    ratio = np.abs(p1 - p2)/sig
    ok = np.isfinite(ratio)
    out['check1'] = dict(n=int(len(p1)), n_finite=int(ok.sum()),
                         frac_pass=float(np.mean(ratio[ok] < b[ok])),
                         n_fail=int(np.sum(ratio[ok] >= b[ok])),
                         frac_pass_b3_all=float(np.mean(ratio[ok] < 3)),
                         max_ratio_wide=float(ratio[ok & (th > 4)].max()),
                         max_ratio_close=float(ratio[ok & (th <= 4)].max()),
                         sepAU_over_theta1000_p1_median=float(np.median(c['sep_AU']*p1/(1000*th))))
    eta = p1**2*(c['sep_AU']/PC_AU)/1000.0/sig
    rho = np.hypot(f_infl(c['phot_g_mean_mag1'])*e1, f_infl(c['phot_g_mean_mag2'])*e2)/sig
    both = lambda k, f: f(c[k + '1']) & f(c[k + '2'])
    Q = (both('ruwe', lambda t: (t > 0) & (t < 1.4)) & both('astrometric_params_solved', lambda t: t == 31)
         & both('parallax_over_error', lambda t: t > 20) & (c['R_chance_align'] < 0.1) & (p1 > 4))
    s = c['sep_AU']
    # wide-high-acc pairs
    key = {(int(a), int(bb)): i for i, (a, bb) in enumerate(zip(c['source_id1'], c['source_id2']))}
    HA = {}
    nmiss = 0
    with open(pairs_csv) as fh:
        for r in csv.DictReader(fh):
            i = key.get((int(r['source_id1']), int(r['source_id2'])))
            if i is None:
                nmiss += 1
            else:
                HA.setdefault(r['bin_au'], []).append(i)
    out['ha_join'] = dict(missing=nmiss, matched={k: len(v) for k, v in HA.items()})
    samples = []
    for lo, hi in SBINS:
        sb = (s >= lo) & (s < hi)
        samples.append((f'ALL {lo}-{hi}', np.nonzero(sb & ok)[0]))
        samples.append((f'Q {lo}-{hi}', np.nonzero(sb & ok & Q)[0]))
        samples.append((f'Q100 {lo}-{hi}', np.nonzero(sb & ok & Q & (p1 > 10))[0]))
    for k in sorted(HA):
        samples.append((f'HA {k}', np.array(HA[k])))
    samples.append(('ALL any-s', np.nonzero(ok)[0]))
    samples.append(('Q any-s', np.nonzero(ok & Q)[0]))
    samples.append(('Q 2000-30000',np.nonzero((s >= 2000) & (s < 30000) & ok & Q)[0]))
    samples.append(('Q100 2000-30000', np.nonzero((s >= 2000) & (s < 30000) & ok & Q & (p1 > 10))[0]))
    kers = [Kernel(p) for p in kpaths]
    rows = []
    for name, idx in samples:
        row = dict(sample=name, N=int(len(idx)))
        if len(idx) == 0:
            rows.append(row); continue
        e = eta[idx]
        row.update(eta_med=float(np.median(e)), eta_p90=float(np.quantile(e, 0.9)),
                   **{f'f_eta>{t}': float(np.mean(e > t)) for t in ETA_T},
                   rho_med=float(np.median(rho[idx])))
        for K in kers:
            pr = K.predict(e, b[idx], np.ones(len(idx)))
            row[K.name] = pr
        pr = kers[0].predict(e, b[idx], rho[idx])
        row[kers[0].name + '_rhoG'] = pr
        rows.append(row)
        print(name, row['N'], 'eta_med %.3g' % row.get('eta_med', np.nan),
              'f>1 %.4f' % row.get('f_eta>1.0', np.nan),
              ' '.join('%s dP12=%+.4f dP1=%+.4f' % (k, row[k]['dP12'], row[k]['dP1'])
                       for k in row if isinstance(row[k], dict)), flush=True)
    # cross-checks with a3a9 (b=3, rho=1) and with kernel direct sums
    xc = {}
    for K in kers:
        d = {}
        for et in [0.5, 1.37, 2.74, 5.49, 10.97]:
            pr = K.predict(np.array([et]), np.array([3.0]), np.array([1.0]))
            d[str(et)] = dict(retain_abs=pr['retain_rel']*erf(3/np.sqrt(2)), P1=pr['P1'], P12=pr['P12'],
                              dP1=pr['dP1'], dP12=pr['dP12'], medx=pr['medx'], medx_base=pr['medx_base'],
                              med=pr['med'], med_base=pr['med_base'])
        xc[K.name] = d
    out['eta_grid'] = xc
    out['rows'] = rows
    json.dump(out, open(outp + '.json', 'w'), indent=1, default=float)
    with open(outp + '.csv', 'w', newline='') as fh:
        wr = csv.writer(fh, lineterminator='\n')
        keys = ['N', 'eta_med', 'eta_p90'] + [f'f_eta>{t}' for t in ETA_T] + ['rho_med']
        ks = [k for k in rows[0] if isinstance(rows[0][k], dict)]
        sub = ['retain_rel', 'P1', 'dP1', 'P12', 'dP12', 'med', 'medx', 'medx_base']
        wr.writerow(['sample'] + keys + [f'{k}:{s}' for k in ks for s in sub])
        for r in rows:
            wr.writerow([r['sample'], r['N']] + ['%.6g' % r.get(k, np.nan) for k in keys[1:]]
                        + ['%.6g' % r[k][s] if k in r else '' for k in ks for s in sub])
    print(json.dumps({k: out[k] for k in ('check1', 'ha_join')}, indent=1))


if __name__ == '__main__':
    main()
