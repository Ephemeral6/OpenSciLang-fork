"""Independent re-computation of the wide-high-acc projection-only comparison.
Usage: python analyze.py PAIRS_CSV THERMAL_JSON TAIL_JSON [CIRC_JSON TRUEANOM_JSON]
Only n, k and medians per bin are taken from PAIRS_CSV.
"""
import sys, csv, json, math
import numpy as np
import mpmath as mp
from scipy.stats import beta, binom
from scipy.optimize import linprog, brentq

mp.mp.dps = 40
E0 = 0.999
W = 1 - E0 * E0


def P_closed(u):
    x = mp.mpf(u) ** 2 / 2
    q = mp.sqrt(1 - x * x)
    return q ** 3 - 3 * x * mp.acos(x) + 3 * x * x * mp.log((1 + q) / x)


def P_quad(u):
    x = mp.mpf(u) ** 2 / 2
    return mp.quad(lambda t: (1 - x / mp.cos(t)) ** 3 * mp.cos(t), [0, mp.acos(x)])


def load_bins(path):
    g = {}
    for r in csv.DictReader(open(path, encoding='utf-8')):
        g.setdefault(r['bin_au'], []).append(float(r['u']))
    out = []
    for b in sorted(g, key=lambda s: int(s.split('-')[0])):
        us = np.sort(np.array(g[b])); n = len(us)
        m = 0.5 * (us[(n - 1) // 2] + us[n // 2])
        out.append(dict(bin=b, n=n, k=int((us > 1.2).sum()), m=float(m)))
    return out


def main():
    pairs, thj, taj = sys.argv[1:4]
    th = json.load(open(thj)); ta = json.load(open(taj))
    thr = th['thresholds']; assert thr == ta['thresholds']
    say = print
    say('## A. closed form vs quadrature vs own Kepler MC (full thermal, no truncation)')
    for j, u in enumerate(thr):
        pc, pq = P_closed(u), P_quad(u)
        pm = th['count_all'][j] / th['n_all']; se = math.sqrt(pm * (1 - pm) / th['n_all'])
        say(f'u={u:.12g}: closed {mp.nstr(pc, 16)}  quad rel.diff {mp.nstr(abs(pc - pq) / pc, 3)}'
            f'  MC {pm:.8f} +- {se:.1e}  (MC-closed)/se = {(pm - float(pc)) / se:+.2f}')
    say('MC kepler max residual', th['kepler_maxres'], ' tail', ta['kepler_maxres'], ' P(u>sqrt2) count', th['above_sqrt2'],
        ' umax', round(th['umax'], 6), ' N', th['n_all'], ' Ntail', ta['n_all'])

    say('\n## B. truncated model e<=0.999: P = (Pinf - w D)/(1-w), D from own tail MC')
    P = {}; PSE = {}
    for j, u in enumerate(thr):
        D = ta['count_all'][j] / ta['n_all']; Dse = math.sqrt(D * (1 - D) / ta['n_all'])
        p = (float(P_closed(u)) - W * D) / (1 - W); pse = W * Dse / (1 - W)
        pdir = th['count_trunc'][j] / th['n_trunc']; dse = math.sqrt(pdir * (1 - pdir) / th['n_trunc'])
        P[u] = p; PSE[u] = pse
        say(f'u={u:.12g}: D={D:.6f}+-{Dse:.1e}  P={p:.10f} +- {pse:.1e}   direct truncated MC {pdir:.8f} +- {dse:.1e}'
            f'  diff/se {(pdir - p) / math.hypot(dse, pse):+.2f}')
    p12, p12se = P[1.2], PSE[1.2]
    say(f'P(1.2) = {p12:.9f} +- {p12se:.1e};  reported interval [0.00808900, 0.00808959]: '
        f'{"inside" if 0.00808900 <= p12 <= 0.00808959 else "OUTSIDE"}')
    say(f'thermal median (truncated MC histogram bin) {th["median_bin"]}  (reported 0.549402)')

    bins = load_bins(pairs)
    say('\n## C. per-bin inputs from pairs.csv and F_i = P(U <= m_i)')
    rep_F = {'250-500': (0.4659777, 0.4660032), '500-1000': (0.5107377, 0.5107610), '1000-1500': (0.4897637, 0.4897875)}
    for b in bins:
        u = min(thr, key=lambda t: abs(t - b['m'])); assert abs(u - b['m']) < 1e-9, (u, b['m'])
        b['F'] = 1 - P[u]; b['Fse'] = PSE[u]
        lo, hi = rep_F[b['bin']]
        say(f"{b['bin']}: n={b['n']} k={b['k']} median={b['m']:.12f}  F={b['F']:.8f} +- {b['Fse']:.1e}"
            f"  reported [{lo}, {hi}] -> {'inside' if lo - 3*b['Fse'] <= b['F'] <= hi + 3*b['Fse'] else 'OUTSIDE'}")

    rep_k = {('250-500', 40): (5, 17), ('500-1000', 40): (11, 28), ('1000-1500', 40): (4, 16),
             ('250-500', 240): (3, 20), ('500-1000', 240): (8, 31), ('1000-1500', 240): (2, 18)}
    rep_med = {('250-500', 40): 'low', ('500-1000', 40): 'inside', ('1000-1500', 40): 'inside'}
    rep_tail = {'250-500': 1.331e-5, '500-1000': 7.110e-29, '1000-1500': 2.107e-11}
    say('\n## D. prediction bands')
    plo, phi = p12 - 3 * p12se, p12 + 3 * p12se
    cons = {}
    for inv in (40, 240):
        a = 1 / inv
        for b in bins:
            n, k = b['n'], b['k']
            if n % 2:
                r = (n + 1) // 2; Lo = beta.ppf(a, r, n - r + 1); Hi = beta.ppf(1 - a, r, n - r + 1)
            else:
                Lo = beta.ppf(a, n // 2, n // 2 + 1); Hi = beta.ppf(1 - a, n // 2 + 1, n // 2)
            cls = 'low' if b['F'] < Lo else ('high' if b['F'] > Hi else 'inside')
            kb = [(int(binom.ppf(a, n, p)), int(binom.ppf(1 - a, n, p))) for p in (plo, p12, phi)]
            A = beta.ppf(a, k, n - k + 1); C = beta.ppf(1 - a, k + 1, n - k)
            A2 = brentq(lambda p: binom.sf(k - 1, n, p) - a, 1e-6, 0.5, xtol=1e-15)
            cons[(inv, b['bin'])] = dict(Lo=Lo, Hi=Hi, A=A, C=C, F=b['F'], m=b['m'])
            say(f"1/{inv} {b['bin']}: median F={b['F']:.6f} band [{Lo:.6f},{Hi:.6f}] -> {cls}"
                f"{'  (reported ' + rep_med[(b['bin'], inv)] + ')' if (b['bin'], inv) in rep_med else ''};"
                f" k band at p-3se/p/p+3se {kb} reported {rep_k[(b['bin'], inv)]}; k={k}; A={A:.8f} (brentq {A2:.8f}) C={C:.8f}")
        if inv == 40:
            for b in bins:
                t = mp.betainc(b['k'], b['n'] - b['k'] + 1, 0, phi, regularized=True)
                say(f"  P(K>=k) under p<= {phi:.9f}: {mp.nstr(t, 5)}  reported upper bound {rep_tail[b['bin']]}")

    say('\n## E. common mixture (1-eta) P0 + eta Q, Q arbitrary: LP feasibility, bisection on eta')
    order = sorted(bins, key=lambda b: b['m'])  # m1 < m3 < m2

    def feasible(eta, inv, drop=None, eps=1e-12):
        A_ub = []; b_ub = []
        # variables q0..q3 for intervals up to each sorted median and (last median,1.2], q4 for U>1.2
        for j, b in enumerate(order):
            c = cons[(inv, b['bin'])]
            if drop == b['bin']:
                continue
            row = [eta if i <= j else 0 for i in range(5)]
            base = (1 - eta) * b['F']
            A_ub.append(row); b_ub.append(c['Hi'] - base)
            A_ub.append([-x for x in row]); b_ub.append(base - c['Lo'])
        for b in bins:
            c = cons[(inv, b['bin'])]
            row = [0, 0, 0, 0, eta]; base = (1 - eta) * p12
            A_ub.append(row); b_ub.append(c['C'] - base)
            A_ub.append([-x for x in row]); b_ub.append(base - c['A'] - eps)
        r = linprog(np.zeros(5), A_ub=A_ub, b_ub=b_ub, A_eq=[[1] * 5], b_eq=[1], bounds=[(0, 1)] * 5, method='highs')
        return r.status == 0, (r.x if r.status == 0 else None)

    rep_eta = {40: (5.296, 5.301), 240: (3.0875, 3.0924)}
    for inv in (40, 240):
        lo, hi = 0.0, 0.5
        assert not feasible(lo, inv)[0] and feasible(hi, inv)[0]
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if feasible(mid, inv)[0]:
                hi = mid
            else:
                lo = mid
        ok, x = feasible(hi, inv)
        c1 = cons[(inv, '250-500')]; c2 = cons[(inv, '500-1000')]
        F1 = c1['F']
        eta_formula = 1 - (1 - c1['Lo'] - c2['A']) / (1 - F1 - p12)
        say(f"1/{inv}: LP inf eta = {100*hi:.5f}%  closed formula {100*eta_formula:.5f}%  reported {rep_eta[inv]}%"
            f"  -> {'inside' if rep_eta[inv][0]-0.002 <= 100*hi <= rep_eta[inv][1]+0.002 else 'OUTSIDE'};  Q masses at inf {np.round(x, 4)}")
        # sensitivity of eta to the model-probability uncertainty (F1 and p at +-3 se)
        etas = []
        for dF in (-3, 3):
            for dp in (-3, 3):
                F1x = F1 + dF * c1.get('Fse', bins[0]['Fse']); px = p12 + dp * p12se
                etas.append(1 - (1 - c1['Lo'] - c2['A']) / (1 - F1x - px))
        say(f"   formula eta range for F1, p at +-3 se: {100*min(etas):.5f}% .. {100*max(etas):.5f}%")
        for drop in ('250-500',):
            lo, hi = 0.0, 0.5
            for _ in range(60):
                mid = 0.5 * (lo + hi)
                if feasible(mid, inv, drop=drop)[0]:
                    hi = mid
                else:
                    lo = mid
            say(f"   negative control: drop the {drop} median constraint -> inf eta {100*hi:.5f}%")

    if len(sys.argv) > 5:
        say('\n## F. controls')
        for f in sys.argv[4:6]:
            j = json.load(open(f)); i = j['thresholds'].index(1.2)
            p = j['count_all'][i] / j['n_all']
            say(f"{j['mode']}: N={j['n_all']} P(u>1.2)={p:.5f}  median bin {j.get('median_bin')}  umax {j['umax']:.5f}")


if __name__ == '__main__':
    main()
