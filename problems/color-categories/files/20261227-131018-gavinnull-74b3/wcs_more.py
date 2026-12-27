"""Second-stage independent checks (written after reading the record's claims,
without running or reading the record's programs).
Usage: python -I wcs_more.py DIR_WITH_WCS_TXT_FILES
"""
import sys, os, collections, itertools, random
d = sys.argv[1]
PLACEHOLDER = {'??', '?', '*', 'unknown', ''}
pos = {}
for line in open(os.path.join(d, 'chip.txt'), encoding='latin-1'):
    f = line.rstrip('\n').split('\t')
    if f[0].isdigit():
        pos[(f[1], int(f[2]))] = int(f[0])
dic = collections.defaultdict(lambda: collections.defaultdict(set))
for line in open(os.path.join(d, 'dict.txt'), encoding='utf-8'):
    if line.startswith('#'):
        continue
    f = line.rstrip('\n').split('\t')
    dic[int(f[0])][f[3].strip()].add(f[2].strip())
def valid_code(l, code):
    t = dic[l].get(code)
    return bool(t) and len(t) == 1 and next(iter(t)).lower() not in PLACEHOLDER
ans = collections.defaultdict(dict)
for line in open(os.path.join(d, 'term.txt'), encoding='latin-1'):
    f = line.rstrip('\n').split('\t')
    l, s, c = int(f[0]), int(f[1]), int(f[2])
    code = f[3].strip() if len(f) > 3 else ''
    if valid_code(l, code):
        ans[l][(s, c)] = code
bychip = collections.defaultdict(lambda: collections.defaultdict(dict))
for l in ans:
    for (s, c), code in ans[l].items():
        bychip[l][c][s] = code

def stats(pairs):
    n = len(pairs)
    a = collections.Counter(x for x, _ in pairs); b = collections.Counter(y for _, y in pairs)
    T = set(a) | set(b)
    p = {t: a[t] / n for t in T}; q = {t: b[t] / n for t in T}
    D = sum(abs(p[t] - q[t]) for t in T) / 2
    I = 1 - sum(p[t] * q[t] for t in T)
    U = min(1, 2 - max(p[t] + q[t] for t in T))
    R = sum(x != y for x, y in pairs) / n
    return n, a, b, D, I, U, R

rows = 'BCDEFGHI'
combos = []  # (lang, row, hue, pairs, A-dict, B-dict)
langs = []
for l in sorted(ans):
    rec = []
    for r in rows:
        for h in range(1, 41):
            c1, c2 = pos[(r, h)], pos[(r, h % 40 + 1)]
            A, B = bychip[l][c1], bychip[l][c2]
            common = sorted(set(A) & set(B))
            if len(common) >= 10:
                rec.append((l, r, h, [(A[s], B[s]) for s in common], A, B))
    if len(rec) >= 300:
        langs.append(l); combos += rec
print('langs', len(langs), 'combos', len(combos))

# gaps in attainable integer switch counts (complete pairing)
def attainable_complete(a, b, n):
    T = sorted(set(a) | set(b))
    lo = n - sum(min(a[t], b[t]) for t in T)
    hi = n - max([0] + [a[t] + b[t] - n for t in T])
    if len(T) <= 1:
        return {0}, lo, hi
    if len(T) == 2:
        return set(range(lo, hi + 1, 2)), lo, hi
    if all(a[t] == b[t] for t in T):
        return set(range(lo, hi + 1)) - {lo + 1}, lo, hi
    return set(range(lo, hi + 1)), lo, hi

# brute-force the gap rule
def brute_gap(n, K):
    # every ordered pair of margins over K codes (margins using fewer codes included)
    bad = cases = all4 = 0
    ys = {y: set(itertools.permutations(y)) for y in itertools.combinations_with_replacement(range(K), n)}
    for x in ys:
        for ycnt, perms in ys.items():
            ks = {sum(x[i] != y[i] for i in range(n)) for y in perms}
            a = collections.Counter(x); b = collections.Counter(ycnt)
            rule, lo, hi = attainable_complete(a, b, n)
            cases += 1; all4 += len(set(a) | set(b)) == K
            if ks != rule:
                bad += 1
    return cases, all4, bad
for n_ in range(1, 8):
    print('gap-rule brute n=%d K<=4 margin pairs %d, using all 4 codes %d, mismatches %d' % ((n_,) + brute_gap(n_, 4)))
ngap = 0
for l, r, h, pairs, A, B in combos:
    n, a, b, *_ = stats(pairs)
    rule, lo, hi = attainable_complete(a, b, n)
    if rule != set(range(lo, hi + 1)):
        ngap += 1
print('combos with a gap', ngap)

# unpaired bounds brute force
def unpaired_formula(a, b, A, B, m):
    T = set(a) | set(b)
    lo = max(0, m - sum(min(a[t], b[t]) for t in T))
    hi = min(m, A + B - max(a[t] + b[t] for t in T))
    return lo, hi
bad = badfull = 0; cases = 0; nfull = 0
for K in (2, 3):
    P = [(i, j) for i in range(K) for j in range(K)]
    for m in range(1, 4):
        for ea in range(0, 3):
            for eb in range(0, 3):
                res = collections.defaultdict(set)
                for cp in itertools.combinations_with_replacement(P, m):
                    for xa in itertools.combinations_with_replacement(range(K), ea):
                        for xb in itertools.combinations_with_replacement(range(K), eb):
                            a = collections.Counter([x for x, _ in cp] + list(xa))
                            b = collections.Counter([y for _, y in cp] + list(xb))
                            key = (tuple(a[t] for t in range(K)), tuple(b[t] for t in range(K)))
                            res[key].add(sum(x != y for x, y in cp))
                for (ta, tb), rs in res.items():
                    cases += 1
                    a = collections.Counter(dict(enumerate(ta))); b = collections.Counter(dict(enumerate(tb)))
                    lo, hi = unpaired_formula(a, b, m + ea, m + eb, m)
                    if min(rs) != lo or max(rs) != hi:
                        bad += 1
                    if not (ea or eb):
                        nfull += 1
                    elif rs != set(range(lo, hi + 1)):
                        badfull += 1
print('unpaired brute cases', cases, '(no one-chip respondent: %d, reachability tested: %d)' % (nfull, cases - nfull),
      'endpoint mismatches', bad, 'gap mismatches when someone answered one chip', badfull)

# full-answer TV vs common-respondent R
ndiff = nexceed = 0
for l, r, h, pairs, A, B in combos:
    if set(A) != set(B):
        ndiff += 1
        a = collections.Counter(A.values()); b = collections.Counter(B.values())
        T = set(a) | set(b)
        Dfull = sum(abs(a[t] / len(A) - b[t] / len(B)) for t in T) / 2
        R = sum(x != y for x, y in pairs) / len(pairs)
        if Dfull > R + 1e-12:
            nexceed += 1
        if l == 81 and r == 'I' and h == 34:
            print('Patep I34/I35 A', len(A), 'B', len(B), 'm', len(pairs), 'switch', round(R * len(pairs)), 'Dfull', round(100 * Dfull, 2))
print('combos with different valid sets', ndiff, 'Dfull>R', nexceed)

# odd/even split
def lang_table(sel):
    out = {}
    for l, r, h, pairs, A, B in combos:
        if sel(l):
            out.setdefault(l, []).append(stats(pairs))
    return out
odd = lang_table(lambda l: l % 2 == 1); even = lang_table(lambda l: l % 2 == 0)
def summary(tab, name):
    mD = [sum(s[3] for s in v) / len(v) for v in tab.values()]
    mR = [sum(s[6] for s in v) / len(v) for v in tab.values()]
    mI = [sum(s[4] for s in v) / len(v) for v in tab.values()]
    both = sum(1 for i in range(len(mD)) if mR[i] - mD[i] >= 0.05 and mI[i] - mR[i] >= 0.05)
    fails = [l for l, i in zip(tab, range(len(mD))) if not (mR[i] - mD[i] >= 0.05 and mI[i] - mR[i] >= 0.05)]
    print(name, 'langs', len(tab), 'pairs', sum(len(v) for v in tab.values()),
          'meanD %.2f R %.2f I %.2f' % tuple(100 * sum(x) / len(x) for x in (mD, mR, mI)), 'both>=5pp', both, 'fails', fails,
          'persons', sum(s[0] for v in tab.values() for s in v))
summary(odd, 'odd'); summary(even, 'even')
pe = set();
for l, r, h, pairs, A, B in combos:
    if l % 2 == 0:
        pe |= {(l, s) for s in set(A) & set(B)}
print('even respondents', len(pe))

# estimators; MAE = language-equal mean of pair-equal mean |est-R|
def fit_ols(X, y):
    import numpy as np
    X = np.column_stack([np.ones(len(y))] + X); return np.linalg.lstsq(X, np.array(y), rcond=None)[0]
import numpy as np
oD = [s[3] for v in odd.values() for s in v]; oI = [s[4] for v in odd.values() for s in v]; oR = [s[6] for v in odd.values() for s in v]
# pair-level OLS and language-weighted OLS variants
w = np.array([1 / len(v) for v in odd.values() for s in v])
def wls(Xcols, y, w):
    X = np.column_stack([np.ones(len(y))] + Xcols); W = np.sqrt(w)
    return np.linalg.lstsq(X * W[:, None], np.array(y) * W, rcond=None)[0]
cD_p = fit_ols([np.array(oD)], oR); cD_w = wls([np.array(oD)], oR, w)
cDI_p = fit_ols([np.array(oD), np.array(oI)], oR); cDI_w = wls([np.array(oD), np.array(oI)], oR, w)
print('calib D pair-OLS', cD_p, 'lang-weighted', cD_w)
print('calib D+I pair-OLS', cDI_p, 'lang-weighted', cDI_w)
ests = {
    'D': lambda s: s[3], 'I': lambda s: s[4], 'mid': lambda s: (s[3] + s[5]) / 2, 'H': lambda s: (s[3] + s[4]) / 2,
    'calD_pair': lambda s: cD_p[0] + cD_p[1] * s[3], 'calD_w': lambda s: cD_w[0] + cD_w[1] * s[3],
    'DI_pair': lambda s: cDI_p[0] + cDI_p[1] * s[3] + cDI_p[2] * s[4], 'DI_w': lambda s: cDI_w[0] + cDI_w[1] * s[3] + cDI_w[2] * s[4],
}
lang_err = {}
for k, f in ests.items():
    lang_err[k] = {l: sum(abs(f(s) - s[6]) for s in v) / len(v) for l, v in even.items()}
    print('MAE even', k, '%.2f' % (100 * np.mean(list(lang_err[k].values()))))
Hbetter = [l for l in even if lang_err['H'][l] < lang_err['D'][l]]
print('H better than D in', len(Hbetter), 'of', len(even), 'exceptions', [l for l in even if l not in Hbetter])
for cal in ('calD_pair', 'calD_w'):
    print(cal, 'langs where it beats H', [l for l in even if lang_err[cal][l] < lang_err['H'][l]])
    diff = np.array([lang_err[cal][l] - lang_err['H'][l] for l in even])
    rng = np.random.default_rng(1); bs = [diff[rng.integers(0, len(diff), len(diff))].mean() for _ in range(10000)]
    print(' mean gain %.2f pp, 95%% %.2f..%.2f' % (100 * diff.mean(), 100 * np.percentile(bs, 2.5), 100 * np.percentile(bs, 97.5)))

# identical-frequency combos
ident = [];
for l, r, h, pairs, A, B in combos:
    n, a, b, D, I, U, R = stats(pairs)
    if a == b:
        ident.append((round(R * n), n, l, r, h, sorted(a.values(), reverse=True)))
print('identical-frequency combos', len(ident), 'with switches', sum(1 for x in ident if x[0] > 0))
ident.sort(key=lambda x: x[0] / x[1], reverse=True)
top = ident[0][0] / ident[0][1]
print('highest rate', [x for x in ident if x[0] * ident[0][1] == ident[0][0] * x[1]], 'next', ident[sum(x[0] / x[1] == top for x in ident):][:3])
# max R-D
best = max(combos, key=lambda c: stats(c[3])[6] - stats(c[3])[3])
n, a, b, D, I, U, R = stats(best[3])
print('max R-D', best[:3], 'n', n, 'R %.2f D %.2f I %.2f H %.2f' % (100 * R, 100 * D, 100 * I, 50 * (D + I)),
      collections.Counter((x, y) for x, y in best[3] if x != y))

# ---- third stage: items described in methods.md (clipping, 10-person expectation, Brier, sensitivity)
from math import comb
clip = lambda v, s: min(max(v, s[3]), s[5])
ests2 = {'regD_clip': lambda s: clip(cD_w[0] + cD_w[1] * s[3], s),
         'regDI_clip': lambda s: clip(cDI_w[0] + cDI_w[1] * s[3] + cDI_w[2] * s[4], s),
         'const': lambda s: float(np.mean([np.mean([t[6] for t in v]) for v in odd.values()]))}
for k, f in ests2.items():
    lang_err[k] = {l: sum(abs(f(s) - s[6]) for s in v) / len(v) for l, v in even.items()}
    print('MAE even', k, '%.2f' % (100 * np.mean(list(lang_err[k].values()))))
order = sorted(even)
for k in ('regD_clip', 'regDI_clip', 'D', 'I', 'mid', 'const'):
    diff = np.array([lang_err[k][l] - lang_err['H'][l] for l in order])
    rng = np.random.default_rng(7); bs = np.sort([diff[rng.integers(0, 47, 47)].mean() for _ in range(10000)])
    print(k, 'minus H %.2f pp, 95%% %.2f..%.2f, H better in %d, other better in %s' % (100 * diff.mean(), 100 * bs[249], 100 * bs[9749], int((diff > 0).sum()), [l for l in order if diff[order.index(l)] < 0] if (diff < 0).sum() < 6 else int((diff < 0).sum())))

# 10-person subsets: exact expectations (own derivation)
def exp10(pairs, s=10):
    m = len(pairs)
    n, a, b, D, I, U, R = stats(pairs)
    T = set(a) | set(b); tot = comb(m, s); ED = 0.0
    for t in T:
        u = sum(1 for x, y in pairs if x == t and y != t); v = sum(1 for x, y in pairs if y == t and x != t)
        acc = 0
        for j in range(0, min(u, s) + 1):
            for l_ in range(0, min(v, s - j) + 1):
                acc += abs(j - l_) * comb(u, j) * comb(v, l_) * comb(m - u - v, s - j - l_)
        ED += acc / tot
    ED /= 2 * s
    same_diag = m * (1 - R); same_all = m * m * (1 - I)
    E1mI = (s * (1 - R) + s * (s - 1) * (same_all - same_diag) / (m * (m - 1))) / s ** 2
    return ED, 1 - E1mI, R
evpairs = collections.defaultdict(list)
for l, r, h, pairs, A, B in combos:
    if l % 2 == 0:
        evpairs[l].append(exp10(pairs))
both10 = sum(1 for l, v in evpairs.items() if np.mean([x[2] - x[0] for x in v]) >= 0.05 and np.mean([x[1] - x[2] for x in v]) >= 0.05)
print('10-person expectation: even languages meeting both', both10, 'of', len(evpairs))

# leave-one-person-out Brier for D, I, H (person -> pair -> language equal weights)
def brier(f):
    langs_b = []
    for l in order:
        pb = []
        for l2, r, h, pairs, A, B in combos:
            if l2 != l: continue
            m = len(pairs); errs = []
            for i in range(m):
                rest = pairs[:i] + pairs[i + 1:]
                s = stats(rest); y = 1.0 if pairs[i][0] != pairs[i][1] else 0.0
                errs.append((f(s) - y) ** 2)
            pb.append(sum(errs) / m)
        langs_b.append(sum(pb) / len(pb))
    return float(np.mean(langs_b))
print('Brier D %.6f H %.6f I %.6f' % (brier(lambda s: s[3]), brier(lambda s: (s[3] + s[4]) / 2), brier(lambda s: s[4])))

# sensitivity: drop 62; drop 62,33,77,80,86,105 (H, D need no refit)
for drop in ({62}, {62, 33, 77, 80, 86, 105}):
    keep = [l for l in order if l not in drop]
    print('drop', sorted(drop), 'holdout langs', len(keep), 'pairs', sum(len(even[l]) for l in keep),
          'MAE D %.2f H %.2f' % (100 * np.mean([lang_err['D'][l] for l in keep]), 100 * np.mean([lang_err['H'][l] for l in keep])))

# near-identical answer sheets: >=300 common valid chromatic chips, agreement > 95%
for l in langs:
    spk = collections.defaultdict(dict)
    for (s, c), code in ans[l].items():
        spk[s][c] = code
    # chromatic chips only (exclude hue column 0)
    chrom = {pos[k] for k in pos if k[1] != 0}
    S = sorted(spk); cnt = 0
    for i in range(len(S)):
        for j in range(i + 1, len(S)):
            com = [c for c in spk[S[i]] if c in spk[S[j]] and c in chrom]
            if len(com) >= 300 and sum(spk[S[i]][c] == spk[S[j]][c] for c in com) / len(com) > 0.95:
                cnt += 1
    if cnt:
        print('near-identical sheet pairs lang', l, cnt)
