"""Independent check of record wide-rv-bounds (Claude Opus 5.5, for GavinNull).

usage: python -I verify.py SAMPLE_CSV NB_CSV RV_CSV DIFFERENTIAL_CSV SEVEN_CSV [AGIS_CSV]

Inputs: EDR3 per-pair astrometry (wide-orbit-feasibility/sample.csv), the DR4
dr3_neighbourhood and gaia_source RV rows fetched by fetch.py, and (only for the
comparison at the end) the record's differential.csv / seven.csv.

Model (re-derived, see record text): star i at distance A/p_i au, relative
velocity V = V2 - V1, bound iff r |V|^2 < 2 G* lam M.  Along the bisector
e_z = (n1+n2)/|n1+n2|:  V_z = C (v2 - v1) - S (t1 + t2), |t_i| <= K|mu_i|/p_i.
Hence |v2 - v1| < Dmax = T + sqrt(2 G* lam M+ / s-)/C.  Exclusion if
|c| - H >= Dmax, H = k(s1+s2) + 2b.  All certificate inequalities use mpmath
interval arithmetic (outward rounding); witnesses are float points checked in
interval arithmetic.
"""
import csv, math, sys
from fractions import Fraction
from mpmath import iv, mp
from mpmath.libmp import to_rational

iv.dps = 40
mp.dps = 40

def I(x):
    """decimal strings -> enclosing interval; floats (witness coordinates) -> their exact binary value"""
    return iv.mpf(x) if isinstance(x, float) else iv.mpf(str(x))

PI = iv.pi
A = I(648000000) / PI                      # au * mas
K = I(149597870700) / I(31557600000)       # km/s per (mas/yr / mas)
GS = I(132712440018000000000) / (I(149597870700) * I(10) ** 6)  # au (km/s)^2
LAM = I('1.1')
COEF = [I('3.129'), I('-1.5406'), I('0.27513'), I('-0.021661'), I('0.0005991')]
LN10 = iv.log(I(10))
K_SIG, B_KMS = 3, I('0.5')
CHI = 5                                     # sqrt of the 25 budget

def rv_interval(a, e):
    """allowed RV interval a +- (3 e + 0.5): (float lo, float hi, exact lo, exact hi); the float
    end points are rounded inward, so every float candidate in [lo, hi] lies in the exact interval"""
    lo = Fraction(a) - K_SIG * Fraction(e) - Fraction(1, 2)
    hi = Fraction(a) + K_SIG * Fraction(e) + Fraction(1, 2)
    flo, fhi = float(lo), float(hi)
    if Fraction(flo) < lo:
        flo = math.nextafter(flo, math.inf)
    if Fraction(fhi) > hi:
        fhi = math.nextafter(fhi, -math.inf)
    return flo, fhi, lo, hi

def mass(g):
    lg = COEF[0] + g * (COEF[1] + g * (COEF[2] + g * (COEF[3] + g * COEF[4])))
    return iv.exp(lg * LN10)

def dlogm(g):
    return COEF[1] + g * (2 * COEF[2] + g * (3 * COEF[3] + g * 4 * COEF[4]))

G_RANGE = [None, None]

def mass_upper(g_lo, g_hi, n=8):
    """rigorous upper bound of m on [g_lo, g_hi]: if d(log m)/dg < 0 is certified on every
    subinterval, m is decreasing and m(g_lo) is the maximum; otherwise fall back to the
    (looser) interval enclosure on subintervals."""
    lo, hi = mp.mpf(g_lo), mp.mpf(g_hi)
    G_RANGE[0] = lo if G_RANGE[0] is None else min(G_RANGE[0], lo)
    G_RANGE[1] = hi if G_RANGE[1] is None else max(G_RANGE[1], hi)
    subs = [iv.mpf([lo + (hi - lo) * j / n, lo + (hi - lo) * (j + 1) / n]) for j in range(n)]
    if all(dlogm(s).b < 0 for s in subs):
        return mass(iv.mpf(lo)).b
    return max(mass(s).b for s in subs)

def unit(ra, dec):
    a, d = I(ra) * PI / 180, I(dec) * PI / 180
    return [iv.cos(d) * iv.cos(a), iv.cos(d) * iv.sin(a), iv.sin(d)]

def norm(v):
    return iv.sqrt(sum(x * x for x in v))

def star(r, i):
    g = lambda k: r[k + str(i)]
    return dict(ra=g('ra'), dec=g('dec'), p=g('parallax'), ep=g('parallax_error'),
                pa=g('pmra'), pd=g('pmdec'), ea=g('pmra_error'), ed=g('pmdec_error'),
                rpa=g('parallax_pmra_corr'), rpd=g('parallax_pmdec_corr'), rad=g('pmra_pmdec_corr'),
                G=g('phot_g_mean_mag'), F=g('phot_g_mean_flux_over_error'))

def dmax(s1, s2):
    """interval upper bound of the necessary |v2-v1| bound; returns (Dmax, T, C, Mplus, s_minus)"""
    n1, n2 = unit(s1['ra'], s1['dec']), unit(s2['ra'], s2['dec'])
    S = norm([b - a for a, b in zip(n1, n2)]) / 2
    C = iv.sqrt(1 - S * S)
    smin = 0
    T = 0
    M = 0
    for s in (s1, s2):
        p, ep = I(s['p']), I(s['ep'])
        pm, pp = p - CHI * ep, p + CHI * ep
        assert pm.a > 0
        smin = smin + A * S / pp
        q = iv.sqrt(I(s['ea']) ** 2 + I(s['ed']) ** 2)
        mu = iv.sqrt(I(s['pa']) ** 2 + I(s['pd']) ** 2)
        T = T + K * (mu + CHI * q) / pm
        G, F = I(s['G']), I(s['F'])
        glo = G + 5 * iv.log(pm / 100) / LN10 - I('2.5') * iv.log(1 + CHI / F) / LN10
        ghi = G + 5 * iv.log(pp / 100) / LN10 - I('2.5') * iv.log(1 - CHI / F) / LN10
        M = M + mass_upper(glo.a, ghi.b)
    T = T * S / C
    D = T + iv.sqrt(2 * GS * LAM * M / smin) / C
    return D, T, C, M, smin

# ---------------- witnesses (float point, interval check) ----------------

def common_point(s1, s2):
    """equal-parallax point: inverse-variance mean, conditional-mean proper motions"""
    w1, w2 = 1 / float(s1['ep']) ** 2, 1 / float(s2['ep']) ** 2
    pbar = (float(s1['p']) * w1 + float(s2['p']) * w2) / (w1 + w2)
    out = []
    for s in (s1, s2):
        dp = pbar - float(s['p'])
        z = dp / float(s['ep'])
        out.append(dict(p=pbar, z=z,
                        pa=float(s['pa']) + float(s['rpa']) * float(s['ea']) * z,
                        pd=float(s['pd']) + float(s['rpd']) * float(s['ed']) * z))
    return out

def kinematics(s1, s2, pt, ivl=True):
    """positions and tangential velocities at point pt, interval or float"""
    cv = I if ivl else float
    res = []
    for s, q in zip((s1, s2), pt):
        a, d = cv(s['ra']) * (PI if ivl else math.pi) / 180, cv(s['dec']) * (PI if ivl else math.pi) / 180
        co, si = (iv.cos, iv.sin) if ivl else (math.cos, math.sin)
        n = [co(d) * co(a), co(d) * si(a), si(d)]
        east = [-si(a), co(a), 0 * si(a)]
        north = [-si(d) * co(a), -si(d) * si(a), co(d)]
        p = cv(q['p'])
        kk = K if ivl else float(K.mid)
        aa = A if ivl else float(A.mid)
        tau = [kk / p * (cv(q['pa']) * e + cv(q['pd']) * nn) for e, nn in zip(east, north)]
        res.append((n, aa / p, tau))
    return res

def best_rv(kin, I1, I2):
    """float minimiser of |W + v2 n2 - v1 n1|^2 over v1 in I1, v2 in I2 (None = free)"""
    (n1, d1, t1), (n2, d2, t2) = kin
    W = [b - a for a, b in zip(t1, t2)]
    dot = lambda x, y: sum(a * b for a, b in zip(x, y))
    c12 = dot(n1, n2)
    def clamp(x, J):
        return x if J is None else min(max(x, J[0]), J[1])
    def f(v1, v2):
        return sum((w + v2 * b - v1 * a) ** 2 for w, a, b in zip(W, n1, n2))
    # unconstrained: grad = 0 -> [[1,-c],[-c,1]] [v1,v2] = [W.n1, -W.n2]
    det = 1 - c12 * c12
    u1 = (dot(W, n1) - c12 * dot(W, n2)) / det
    u2 = (c12 * dot(W, n1) - dot(W, n2)) / det
    cands = []
    if (I1 is None or I1[0] <= u1 <= I1[1]) and (I2 is None or I2[0] <= u2 <= I2[1]):
        cands.append((u1, u2))
    # edges: fix one variable at an end point, optimise the other and clamp
    for J, which in ((I1, 1), (I2, 2)):
        if J is None:
            continue
        for e in J[:2]:
            if which == 1:
                v1 = e; v2 = clamp(c12 * v1 - dot(W, n2), I2); cands.append((v1, v2))
            else:
                v2 = e; v1 = clamp(c12 * v2 + dot(W, n1), I1); cands.append((v1, v2))
    if not cands:  # both free handled above; one side bounded handled by edges
        cands.append((u1, u2))
    return min(cands, key=lambda c: f(*c))

def mahal(s, q):
    """interval z^T Sigma^-1 z for (parallax, pmra, pmdec) shifts of one star (full 3x3 covariance)"""
    z = [(I(q['p']) - I(s['p'])) / I(s['ep']), (I(q['pa']) - I(s['pa'])) / I(s['ea']),
         (I(q['pd']) - I(s['pd'])) / I(s['ed'])]
    a, b, c = I(s['rpa']), I(s['rpd']), I(s['rad'])
    # correlation matrix [[1,a,b],[a,1,c],[b,c,1]]; adjugate / det
    det = 1 + 2 * a * b * c - a * a - b * b - c * c
    adj = [[1 - c * c, b * c - a, a * c - b], [b * c - a, 1 - b * b, a * b - c], [a * c - b, a * b - c, 1 - a * a]]
    return sum(z[i] * adj[i][j] * z[j] for i in range(3) for j in range(3)) / det

def check_witness(s1, s2, pt, v1, v2, I1, I2, lam=LAM, mass_scale=1):
    """interval check: cost<=25, v in intervals (exact rational test against the decimal end points),
    r|V|^2 < 2 G* lam M; returns (ok, ratio_upper, r_au)"""
    cost = sum(mahal(s, q) for s, q in zip((s1, s2), pt))
    if I1 is not None and not (I1[2] <= Fraction(v1) <= I1[3]):
        return False, None, None
    if I2 is not None and not (I2[2] <= Fraction(v2) <= I2[3]):
        return False, None, None
    kin = kinematics(s1, s2, pt, True)
    (n1, d1, t1), (n2, d2, t2) = kin
    R = [d2 * b - d1 * a for a, b in zip(n1, n2)]
    V = [(tb + I(v2) * b) - (ta + I(v1) * a) for a, b, ta, tb in zip(n1, n2, t1, t2)]
    r = norm(R)
    M = 0
    for s, q in zip((s1, s2), pt):
        M = M + mass(I(s['G']) + 5 * iv.log(I(q['p']) / 100) / LN10)
    ratio = r * sum(x * x for x in V) / (2 * GS * lam * M * mass_scale)
    ok = cost.b <= 25 and ratio.b < 1
    return ok, float(ratio.b), float(r.mid)

def shifted_point(s1, s2, u1, u2):
    """point with standardised parallax shifts u1, u2 and conditional-mean pm"""
    out = []
    for s, z in zip((s1, s2), (u1, u2)):
        out.append(dict(p=float(s['p']) + z * float(s['ep']), z=z,
                        pa=float(s['pa']) + float(s['rpa']) * float(s['ea']) * z,
                        pd=float(s['pd']) + float(s['rpd']) * float(s['ed']) * z))
    return out

def search_witness(s1, s2, I1, I2):
    """own search (scipy SLSQP) over parallax and proper-motion shifts of both stars, flux fixed;
    minimise the energy ratio subject to Mahalanobis cost <= 24.99, then interval-check."""
    import numpy as np
    from scipy.optimize import minimize
    def cov(s):
        sg = np.array([float(s['ep']), float(s['ea']), float(s['ed'])])
        R = np.array([[1, float(s['rpa']), float(s['rpd'])], [float(s['rpa']), 1, float(s['rad'])],
                      [float(s['rpd']), float(s['rad']), 1]])
        return np.linalg.inv(R * np.outer(sg, sg)), sg
    Ci = [cov(s) for s in (s1, s2)]
    def point(x):
        return [dict(p=float(s['p']) + x[3 * i], pa=float(s['pa']) + x[3 * i + 1], pd=float(s['pd']) + x[3 * i + 2])
                for i, s in enumerate((s1, s2))]
    def cost(x):
        return sum(x[3 * i:3 * i + 3] @ Ci[i][0] @ x[3 * i:3 * i + 3] for i in range(2))
    def ratio(x):
        pt = point(x)
        if min(q['p'] for q in pt) <= 0:
            return 1e6
        kf = kinematics(s1, s2, pt, False)
        v1, v2 = best_rv(kf, I1, I2)
        (n1, d1, t1), (n2, d2, t2) = kf
        r = math.dist([d1 * a for a in n1], [d2 * b for b in n2])
        V = [tb + v2 * b - ta - v1 * a for a, b, ta, tb in zip(n1, n2, t1, t2)]
        M = sum(10 ** float(sum(float(c.mid) * gg ** k for k, c in enumerate(COEF)))
                for s, q in zip((s1, s2), pt) for gg in [float(s['G']) + 5 * math.log10(q['p'] / 100)])
        return r * sum(v * v for v in V) / (2 * float(GS.mid) * 1.1 * M)
    sc = np.array([float(s1['ep']), float(s1['ea']), float(s1['ed']), float(s2['ep']), float(s2['ea']), float(s2['ed'])])
    best = None
    w1, w2 = 1 / sc[0] ** 2, 1 / sc[3] ** 2
    pbar = (float(s1['p']) * w1 + float(s2['p']) * w2) / (w1 + w2)
    starts = [np.zeros(6), np.array([pbar - float(s1['p']), 0, 0, pbar - float(s2['p']), 0, 0])]
    for x0 in starts:
        res = minimize(lambda y: ratio(y * sc), x0 / sc, method='SLSQP',
                       constraints=[{'type': 'ineq', 'fun': lambda y: 24.99 - cost(y * sc)}],
                       options={'maxiter': 500, 'ftol': 1e-12})
        if best is None or res.fun < best.fun:
            best = res
    x = best.x * sc
    pt = point(x)
    kf = kinematics(s1, s2, pt, False)
    v1, v2 = best_rv(kf, I1, I2)
    ok, rat, r = check_witness(s1, s2, pt, v1, v2, I1, I2)
    return ok, rat if rat is not None else float('nan'), cost(x), r if r else float('nan')

# ---------------- main ----------------

def load(sample, nbf, rvf):
    pairs = list(csv.DictReader(open(sample, newline='')))
    nb = {}
    for r in csv.DictReader(open(nbf, newline='')):
        nb.setdefault(r['dr3_source_id'], []).append(r)
    match = {}
    for k, rows in nb.items():
        pm = [r for r in rows if r['probable_match'] == 'true']
        pick = pm[0] if len(pm) == 1 else min(rows, key=lambda r: float(r['angular_distance']))
        match[k] = pick['source_id']
    rv = {}
    for r in csv.DictReader(open(rvf, newline='')):
        if r['radial_velocity'] and r['radial_velocity_error'] and float(r['radial_velocity_error']) > 0:
            rv[r['source_id']] = (r['radial_velocity'], r['radial_velocity_error'], r['radial_velocity_origin'])
    return pairs, match, rv

def main(sample, nbf, rvf, difff, sevenf, agisf=None):
    pairs, match, rv = load(sample, nbf, rvf)
    used = list(match.values())
    print('DR3 ids', len(match), 'unique DR4 matches', len(set(used)),
          'changed ids', sum(k != v for k, v in match.items()))
    print('stars with usable DR4 RV', sum(1 for k in match if match[k] in rv))
    both = []
    for r in pairs:
        a, b = match[r['source_id1']], match[r['source_id2']]
        if a in rv and b in rv:
            both.append((r, rv[a], rv[b]))
    print('pairs with both RVs', len(both))
    rec = {r['row1']: r for r in csv.DictReader(open(difff, newline=''))}
    # float pass for all, interval pass where float excess > -2 km/s
    rows = []
    maxdiff = 0.0
    for r, (a1, e1, o1), (a2, e2, o2) in both:
        s1, s2 = star(r, 1), star(r, 2)
        c = I(a2) - I(a1)
        H = K_SIG * (I(e1) + I(e2)) + 2 * B_KMS
        D, T, C, M, smin = dmax(s1, s2)
        ex = abs(c) - H - D
        rr = rec[r['row1']]
        maxdiff = max(maxdiff, abs(float(c.mid) - float(rr['delta4'])), abs(float(H.mid) - float(rr['half4'])),
                      abs(float(D.mid) - float(rr['Dmax'])))
        rows.append(dict(row1=r['row1'], c=c, H=H, D=D, T=T, C=C, M=M, smin=smin, ex=ex,
                         s1=s1, s2=s2, I1=rv_interval(a1, e1), I2=rv_interval(a2, e2),
                         rec_ex=float(rr['excess_kms']), rec_k=float(rr['k_lower']), e1=float(e1), e2=float(e2),
                         origins=(o1, o2)))
    print('max |mine - record| over delta, half-width, Dmax (km/s): %.3g' % maxdiff)
    out = [x for x in rows if x['ex'].a > 0]
    amb = [x for x in rows if x['ex'].a <= 0 < x['ex'].b]
    print('certified out (|c|-H-Dmax > 0, interval lower bound):', len(out), ' undecided:', len(amb))
    recset = {k for k, v in rec.items() if float(v['excess_kms']) > 0}
    mine = {x['row1'] for x in out}
    print('same set as record excess_kms>0:', mine == recset, len(recset))
    print('smallest certified margins (row, lower bound km/s, record excess):')
    for x in sorted(out, key=lambda x: x['ex'].a)[:5]:
        print('  ', x['row1'], '%.6f' % float(x['ex'].a), x['rec_ex'])
    print('origins among out:', sorted({o for x in out for o in x['origins']}))
    # k threshold: exclusion iff |c| - k(s1+s2) - 1 > Dmax
    kd = max(abs((float(((abs(x['c']) - 2 * B_KMS - x['D']) / (x['e1'] + x['e2'])).mid)) - x['rec_k']) for x in out)
    print('max |k_lower mine - record| over the 41: %.3g' % kd)

    # ---- negative controls on the exclusion certificate ----
    fails = 0
    for x in out:
        # shift centre difference toward zero by (excess + 0.01): must no longer exclude
        sh = float(x['ex'].b) + 0.01
        c2 = abs(x['c']) - sh
        if (c2 - x['H'] - x['D']).a > 0:
            fails += 1
        # k at k_lower*1.001 + 0.001 must not exclude
        k2 = (float(((abs(x['c']) - 2 * B_KMS - x['D']) / (x['e1'] + x['e2'])).b)) * 1.001 + 0.001
        if (abs(x['c']) - k2 * (I(x['e1']) + I(x['e2'])) - 2 * B_KMS - x['D']).a > 0:
            fails += 1
    print('negative controls (shifted centre / raised k) still excluding:', fails, '(expected 0)')
    dbl = sum(1 for x in out if (abs(x['c']) - x['H'] - (x['T'] + iv.sqrt(2 * GS * LAM * 2 * x['M'] / x['smin']) / x['C'])).a > 0)
    print('sensitivity: with M+ doubled still excluded:', dbl, 'of', len(out))

    # ---- one-sided witnesses for the 41: each side alone must be feasible ----
    nside = 0
    neg = 0
    hard = []
    for x in out:
        s1, s2 = x['s1'], x['s2']
        pt = common_point(s1, s2)
        assert sum(q['z'] ** 2 for q in pt) <= 25
        kinf = kinematics(s1, s2, pt, False)
        oks = []
        for I1, I2 in ((x['I1'], None), (None, x['I2'])):
            v1, v2 = best_rv(kinf, I1, I2)
            ok, ratio, r = check_witness(s1, s2, pt, v1, v2, I1, I2)
            oks.append((ok, ratio))
        nside += all(o for o, _ in oks)
        if not all(o for o, _ in oks):
            hard.append((x['row1'], oks))
        # negative control: same construction with both intervals must fail
        v1, v2 = best_rv(kinf, x['I1'], x['I2'])
        ok, ratio, r = check_witness(s1, s2, pt, v1, v2, x['I1'], x['I2'])
        neg += ok
    print('41 pairs with equal-parallax witnesses for BOTH one-sided problems:', nside, '; failures:', hard)
    for row, _ in hard:
        x = next(y for y in out if y['row1'] == row)
        for side, (I1, I2) in (('left', (x['I1'], None)), ('right', (None, x['I2']))):
            res = search_witness(x['s1'], x['s2'], I1, I2)
            print('   own optimiser search, row', row, side, ': feasible=%s ratio=%.5f cost=%.4f r=%.0f au' % res)
    print('   G-magnitude range spanned by the bounds so far: %.3f .. %.3f' % (float(G_RANGE[0]), float(G_RANGE[1])))
    print('negative control: same construction with both intervals feasible for', neg, '(expected 0)')
    w_ratios = []
    for x in out:
        pt = common_point(x['s1'], x['s2'])
        kinf = kinematics(x['s1'], x['s2'], pt, False)
        for I1, I2 in ((x['I1'], None), (None, x['I2'])):
            v1, v2 = best_rv(kinf, I1, I2)
            w_ratios.append((check_witness(x['s1'], x['s2'], pt, v1, v2, I1, I2)[1], x['row1']))
    w_ratios.sort(reverse=True)
    print('largest one-sided energy ratio r|V|^2/(2G lam M) (upper bounds):', [('%.4f' % a, b) for a, b in w_ratios[:4]])
    # perturbed witness control: multiply mass by (1/ratio)*0.999 -> must fail
    pf = 0
    for x in out[:41]:
        pt = common_point(x['s1'], x['s2'])
        kinf = kinematics(x['s1'], x['s2'], pt, False)
        v1, v2 = best_rv(kinf, x['I1'], None)
        ok, ratio, _ = check_witness(x['s1'], x['s2'], pt, v1, v2, x['I1'], None)
        if ok:
            ok2, _, _ = check_witness(x['s1'], x['s2'], pt, v1, v2, x['I1'], None, mass_scale=ratio * 0.999)
            pf += ok2
            ok3, _, _ = check_witness(x['s1'], x['s2'], pt, x['I1'][1] + 0.01, v2, x['I1'], None)
            pf += ok3
            # smallest float above the exact decimal upper end point: must be rejected
            vout = float(x['I1'][3])
            while Fraction(vout) <= x['I1'][3]:
                vout = math.nextafter(vout, math.inf)
            ok4, _, _ = check_witness(x['s1'], x['s2'], pt, vout, v2, x['I1'], None)
            pf += ok4
    print('perturbed witnesses accepted (mass scaled below threshold / v1 0.01 or one ulp outside interval):',
          pf, '(expected 0)')
    nin = sum(1 for x in rows for J in (x['I1'], x['I2'])
              if not (J[2] <= Fraction(J[0]) <= Fraction(J[1]) <= J[3]))
    print('float RV intervals not inside the exact decimal intervals:', nin, '(expected 0)')

    # ---- seven separation bounds ----
    seven = {}
    for r in csv.DictReader(open(sevenf, newline='')):
        if r['era'] == 'EDR3':
            seven[r['row1']] = r
    forced_ids = {x['row1'] for x in rows if (abs(x['c']) - x['H'] - x['T']).a > 0 and (abs(x['c']) - x['H'] - x['D']).b < 0}
    print('forced class (T < L < Dmax, interval-certified):', len(forced_ids), 'same as seven.csv:', forced_ids == set(seven))
    for x in rows:
        if x['row1'] not in forced_ids:
            continue
        L = abs(x['c']) - x['H']
        rmax = 2 * GS * LAM * x['M'] / (x['C'] * (L - x['T'])) ** 2
        s1, s2 = x['s1'], x['s2']
        pt = common_point(s1, s2)
        kinf = kinematics(s1, s2, pt, False)
        v1, v2 = best_rv(kinf, x['I1'], x['I2'])
        okn, rn, rnear = check_witness(s1, s2, pt, v1, v2, x['I1'], x['I2'])
        # far witness: no RV constraint, r > rmax; scan standardised parallax shifts on the budget circle
        far = None
        for j in range(720):
            th = 2 * math.pi * j / 720
            for rad in (4.999, 4.9, 4.5, 4.0, 3.0, 2.0, 1.0, 0.5, 0.0):
                u1, u2 = rad * math.cos(th), rad * math.sin(th)
                ptf = shifted_point(s1, s2, u1, u2)
                kf = kinematics(s1, s2, ptf, False)
                (n1, d1, _), (n2, d2, _) = kf
                rf = math.dist([d1 * a for a in n1], [d2 * b for b in n2])
                if rf <= float(rmax.b) * 1.001:
                    continue
                a1, a2 = best_rv(kf, None, None)
                (_, _, t1), (_, _, t2) = kf
                Vf = [tb + a2 * b - ta - a1 * a for a, b, ta, tb in zip(n1, n2, t1, t2)]
                Mf = sum(float(mass(I(s['G']) + 5 * iv.log(I(q['p']) / 100) / LN10).mid) for s, q in zip((s1, s2), ptf))
                if rf * sum(v * v for v in Vf) > 0.999 * 2 * float(GS.mid) * 1.1 * Mf:
                    continue
                ok, ratio, rr = check_witness(s1, s2, ptf, a1, a2, None, None)
                if ok:
                    far = (rr, ratio, u1, u2)
                    break
            if far:
                break
        # certified limit: interval upper end rounded UP to 0.1 au
        rup = math.ceil(Fraction(*to_rational(rmax._mpi_[1])) * 10) / 10
        ref = seven.get(x['row1'], {})
        print('  row %s: r < %.1f au (interval upper end %.6f; record upper_au %s); near witness ok=%s r=%.1f (record %s); far witness r=%s'
              % (x['row1'], rup, float(rmax.b), ref.get('upper_au'), okn, rnear, ref.get('near_au'),
                 None if far is None else '%.0f au (ratio %.3f)' % (far[0], far[1])))

    # ---- AGIS astrometry for the 41 (optional) ----
    if agisf:
        ag = {r['source_id']: r for r in csv.DictReader(open(agisf, newline='')) if r['astro_pipeline'] == '3'}
        okag = 0
        tot = 0
        for x in out:
            r = next(p for p in pairs if p['row1'] == x['row1'])
            ss = []
            for i in (1, 2):
                a = ag.get(match[r['source_id%d' % i]])
                if a is None:
                    break
                s = star(r, i)
                s.update(ra=a['ra'], dec=a['dec'], p=a['parallax'], ep=a['parallax_error'], pa=a['pmra'],
                         pd=a['pmdec'], ea=a['pmra_error'], ed=a['pmdec_error'])
                ss.append(s)
            if len(ss) < 2:
                continue
            tot += 1
            D = dmax(*ss)[0]
            okag += (abs(x['c']) - x['H'] - D).a > 0
        print('AGIS astrometry: of', tot, 'of the 41 with DR4 AGIS rows, still certified out:', okag)


if __name__ == '__main__':
    main(*sys.argv[1:])
