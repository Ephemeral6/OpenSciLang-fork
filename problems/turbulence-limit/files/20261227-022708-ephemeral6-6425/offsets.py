"""Grid-offset check: DNS resampled at experimental y+ positions (S0 - P3), then F(r)+S0-P3.

Usage: python -I offsets.py DATA_DIR. Independent code (Ephemeral6 / Claude Opus 5.5).
Natural cubic spline in y+ per Rome case; linear in ln r between adjacent cases; beyond G the G
template is held fixed (as stated in the record).
"""
import glob
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import recheck as rc  # noqa: E402


def spline(xs, ys):
    n = len(xs)
    h = [xs[i + 1] - xs[i] for i in range(n - 1)]
    a = [0.0] * n; b = [1.0] * n; c = [0.0] * n; d = [0.0] * n
    for i in range(1, n - 1):
        a[i] = h[i - 1]; b[i] = 2 * (h[i - 1] + h[i]); c[i] = h[i]
        d[i] = 6 * ((ys[i + 1] - ys[i]) / h[i] - (ys[i] - ys[i - 1]) / h[i - 1])
    for i in range(1, n):
        m = a[i] / b[i - 1]; b[i] -= m * c[i - 1]; d[i] -= m * d[i - 1]
    M = [0.0] * n
    M[-1] = d[-1] / b[-1]
    for i in range(n - 2, -1, -1):
        M[i] = (d[i] - c[i] * M[i + 1]) / b[i]

    def f(x):
        lo, hi = 0, n - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if xs[mid] > x: hi = mid
            else: lo = mid
        t = h[lo]; A = (xs[hi] - x) / t; B = (x - xs[lo]) / t
        return A * ys[lo] + B * ys[hi] + ((A ** 3 - A) * M[lo] + (B ** 3 - B) * M[hi]) * t * t / 6
    return f


def main(d):
    peaks, S = {}, {}
    for k in rc.RE:
        xs, vs = rc.rome(d, k)
        peaks[k] = rc.three_point(xs, vs)[1]
        S[k] = spline(xs, vs)
    ks = list(rc.RE)
    lr = [math.log(rc.RE[k]) for k in ks]
    coef, L, B = rc.fits([rc.RE[k] for k in ks], [peaks[k] for k in ks])

    def offset(r, xs):
        x = math.log(r)
        if x >= lr[-1]:
            i, w = len(ks) - 2, 1.0
        else:
            i = max(j for j in range(len(ks) - 1) if lr[j] <= x)
            w = (x - lr[i]) / (lr[i + 1] - lr[i])
        k0, k1 = ks[i], ks[i + 1]
        V = lambda y: (1 - w) * S[k0](y) + w * S[k1](y)
        P3 = (1 - w) * peaks[k0] + w * peaks[k1]
        win = [y for y in xs if rc.LO <= y <= rc.HI]
        return max(V(y) for y in win) - P3

    res = {}
    # Superpipe cases 1-6 (bracketed peaks)
    for i in range(1, 7):
        prop = {}
        with open(glob.glob(os.path.join(d, 'spr', '*', f'Properties__Case{i}.txt'))[0]) as f:
            for line in f:
                s = line.rsplit(None, 1)
                if len(s) == 2: prop[s[0].strip()] = s[1]
        r = float(prop['Friction Reynolds number'])
        xs, vs = [], []
        with open(glob.glob(os.path.join(d, 'spr', '*', f'Statistics_Case{i}.txt'))[0]) as f:
            for line in f:
                s = line.split()
                if len(s) == 5 and s[0].isdigit(): xs.append(float(s[2])); vs.append(float(s[4]))
        P = rc.discrete_peak(xs, vs)[2]
        o = offset(r, xs)
        res[f'SP{i}_{r:.0f}'] = dict(P=P, off=o, below_log=L(r) + o - P, below_pow=B(r) + o - P)
    for folder, tag in (('Streamwise component 2022', 'HI22'),):
        for p in sorted(glob.glob(os.path.join(d, 'hi', folder, 'Ret*.txt'))):
            with open(p) as f:
                lines = [l.split() for l in f.read().splitlines()]
            r = float(lines[1][2]); data = [list(map(float, l)) for l in lines[3:] if l]
            xs = [q[0] for q in data]; vs = [q[-1] for q in data]
            P = rc.discrete_peak(xs, vs)[2]; o = offset(r, xs)
            res[f'{tag}_{r:.0f}'] = dict(P=P, off=o, below_log=L(r) + o - P, below_pow=B(r) + o - P)
    # pairwise cross-facility differences after removing F(r)+S0-P3
    def pair(a, b):
        A, Bq = res[a], res[b]
        ra = float(a.split('_')[1]); rb = float(b.split('_')[1])
        raw = A['P'] - Bq['P']
        dl = raw - ((L(ra) + A['off']) - (L(rb) + Bq['off']))
        dp = raw - ((B(ra) + A['off']) - (B(rb) + Bq['off']))
        return [raw, dl, dp]
    res['pairs'] = {'2084-1985': pair('HI22_2084', 'SP1_1985'),
                    '11040-10480': pair('HI22_11040', 'SP4_10480'),
                    '20750-20250': pair('HI22_20750', 'SP5_20250')}
    return res


if __name__ == '__main__':
    for k, v in main(sys.argv[1]).items():
        print(k, {a: (round(b, 4) if isinstance(b, float) else [round(c, 4) for c in b]) for a, b in v.items()})
