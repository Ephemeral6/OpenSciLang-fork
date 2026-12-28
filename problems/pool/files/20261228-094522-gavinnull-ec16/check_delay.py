"""Independent check of Moomkesh et al. 2026 (JPCS 3224 052029) Table 2 delay statistics,
and of the positive-affine invariance of the normalized cross-correlation of Eq. (2)."""
from fractions import Fraction as F

import numpy as np

# Table 2 (pp. 8-9), delays in ms
speeds = [5, 7, 9, 11, 13, 15, 17, 19, 21]
ekf = [3380, 3080, 2700, 2290, 2160, 1880, 1720, 1600, 1600]
lstm = [620, 780, 780, 700, 680, 610, 600, 600, 600]

n = len(speeds)
me, ml = F(sum(ekf), n), F(sum(lstm), n)
red = [1 - F(b, a) for a, b in zip(ekf, lstm)]
print("bins:", n, "speeds:", speeds)
print("mean EKF  = %.4f ms" % float(me))
print("mean LSTM = %.4f ms" % float(ml))
for s, r in zip(speeds, red):
    print("  %2d m/s reduction %.3f %%" % (s, 100 * float(r)))
print("mean of per-bin reductions = %.4f %%" % (100 * float(sum(red) / n)))
print("1 - mean(LSTM)/mean(EKF)   = %.4f %%" % (100 * float(1 - ml / me)))
print("same with rounded means 663.3/2267.8 = %.4f %%" % (100 * (1 - 663.3 / 2267.8)))
print("below-rated (5-11) mean reduction = %.4f %%" % (100 * float(sum(red[:4]) / 4)))
print("above-rated (13-21) mean reduction = %.4f %%" % (100 * float(sum(red[4:]) / 5)))
print("seeds per bin 20 -> 70/15/15 =", 20 * 0.70, 20 * 0.15, 20 * 0.15)


def ncc(v, vh, lag):
    """Eq. (2): sum_i (v_i - vbar)(vh_{i+lag} - vhbar) / sqrt(sum (v-vbar)^2 sum (vh-vhbar)^2)."""
    vb, vhb = v.mean(), vh.mean()
    if lag >= 0:
        num = np.sum((v[: len(v) - lag] - vb) * (vh[lag:] - vhb))
    else:
        num = np.sum((v[-lag:] - vb) * (vh[: len(vh) + lag] - vhb))
    return num / np.sqrt(np.sum((v - vb) ** 2) * np.sum((vh - vhb) ** 2))


def peak_lag(v, vh, maxlag):
    lags = np.arange(-maxlag, maxlag + 1)
    r = np.array([ncc(v, vh, k) for k in lags])
    return lags[np.argmax(r)], r.max()


rng = np.random.default_rng(12345)
dt, N = 0.1, 6000          # 10 Hz, 600 s
theta, sigma, mu = 0.05, 0.4, 11.0   # my own OU parameters (1/s, m/s/sqrt(s), m/s)
v = np.empty(N)
v[0] = mu
for i in range(1, N):
    v[i] = v[i - 1] + theta * (mu - v[i - 1]) * dt + sigma * np.sqrt(dt) * rng.standard_normal()
tau = 0.6                   # my own first-order low-pass time constant (s)
a = dt / (tau + dt)
y = np.empty(N)
y[0] = v[0]
for i in range(1, N):
    y[i] = y[i - 1] + a * (v[i] - y[i - 1])
z = 1.5 * y - 4.0           # positive affine distortion of the same estimate
for name, est in [("low-pass", y), ("1.5*low-pass-4", z)]:
    lag, rmax = peak_lag(v, est, 50)
    rmse = np.sqrt(np.mean((est - v) ** 2))
    print("%-15s peak lag %.1f s  Rmax %.6f  RMSE %.3f m/s" % (name, lag * dt, rmax, rmse))
# negative control: a negative scale flips the sign of R, so the argmax moves
lag_neg, rneg = peak_lag(v, -y, 50)
print("negative control -y: argmax lag %.1f s, Rmax %.4f" % (lag_neg * dt, rneg))
