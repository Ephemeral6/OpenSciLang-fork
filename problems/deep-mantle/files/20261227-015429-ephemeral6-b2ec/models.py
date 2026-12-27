# Readers for SP12RTS (.sph, 21 radial splines, real SH to degree 12) and TX2011 (netCDF grid),
# and projection to complex orthonormal spherical harmonics with Condon-Shortley phase.
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.special import sph_harm_y

SPKNT = np.array([-1.00000, -0.78631, -0.59207, -0.41550, -0.25499, -0.10909, 0.02353, 0.14409, 0.25367, 0.35329,
                  0.44384, 0.52615, 0.60097, 0.66899, 0.73081, 0.78701, 0.83810, 0.88454, 0.92675, 0.96512, 1.00000])
RCMB, RMOHO = 3480.0, 6346.619

def _d3(x0, x1, x2, y0, y1, y2):
    # derivative at x0 of the parabola through three points
    h, h2 = x1 - x0, x2 - x0
    return (y0 * (h * h - h2 * h2) + y1 * h2 * h2 - y2 * h * h) / (h * h2 * (h2 - h))

def spline_basis(xd):
    """value of the 21 basis splines at xd (array), basis j = unit value at knot j,
    cubic, clamped with three-point end derivatives (as described in rspln.f)"""
    out = np.zeros((len(SPKNT), len(xd)))
    x = SPKNT
    for j in range(len(x)):
        y = np.zeros(len(x)); y[j] = 1
        d0 = _d3(x[0], x[1], x[2], y[0], y[1], y[2])
        dn = _d3(x[-1], x[-2], x[-3], y[-1], y[-2], y[-3])
        cs = CubicSpline(x, y, bc_type=((1, d0), (1, dn)))
        v = cs(xd); v[(xd < -1) | (xd > 1)] = 0
        out[j] = v
    return out

def read_sph(path):
    txt = open(path).read().split('\n')
    head = txt[0].split(); lmax = int(head[0])
    vals = np.array([float(t) for line in txt[1:] for t in line.split()])
    nsh = (lmax + 1)**2; nspl = len(vals) // nsh
    assert nspl * nsh == len(vals), (len(vals), nsh)
    return lmax, vals.reshape(nspl, nsh)

def sph_complex(lmax, row):
    """real coefficient row (a_l0, a_l1, b_l1, ...) -> dict (l,m>=0) complex c_lm,
    f = sum_l [a_l0 Y_l0 + sum_m a_lm Re Y_lm + b_lm Im Y_lm], so c_lm = (a - i b)/2"""
    c = {}; i = 0
    for l in range(lmax + 1):
        c[(l, 0)] = row[i] + 0j; i += 1
        for m in range(1, l + 1):
            c[(l, m)] = (row[i] - 1j * row[i + 1]) / 2; i += 2
    return c

def sp12_radial(path, r_km):
    """coefficient rows (len(r), nsh) of SP12RTS at radii r_km (fraction dlnv); zero outside mantle"""
    lmax, C = read_sph(path)
    xd = -1 + 2 * (np.asarray(r_km) - RCMB) / (RMOHO - RCMB)
    Bv = spline_basis(xd)                     # (21 knots, n)
    # file block ip=1..21 -> knot index 21-ip (0-based): block 0 is the Moho knot
    W = Bv[::-1]                               # W[ip] = basis at knot (20-ip)
    return lmax, W.T @ C

def grid_eval(lmax, row, lat, lon):
    th = np.radians(90 - lat); ph = np.radians(lon)
    f = np.zeros_like(th); i = 0
    for l in range(lmax + 1):
        for m in range(0, l + 1):
            Y = sph_harm_y(l, m, th, ph)
            if m == 0:
                f += row[i] * Y.real; i += 1
            else:
                f += row[i] * Y.real + row[i + 1] * Y.imag; i += 2
    return f

def project(field, lat, lon, cellw, lmax=2):
    """complex c_lm = int f conj(Y_lm) dOmega on a lat-lon cell grid (cellw = solid-angle weights)"""
    th = np.radians(90 - lat); ph = np.radians(lon)
    return {(l, m): np.sum(field * np.conj(sph_harm_y(l, m, th, ph)) * cellw)
            for l in range(lmax + 1) for m in range(l + 1)}

def cellgrid(step=2.0, lat0=-89 + 1, lon0=-179 + 1):
    lat = np.arange(-90 + step / 2, 90, step); lon = np.arange(-180 + step / 2, 180, step)
    LA, LO = np.meshgrid(lat, lon, indexing='ij')
    w = np.radians(step) * (np.sin(np.radians(LA + step / 2)) - np.sin(np.radians(LA - step / 2)))
    return LA, LO, w

def real5(c):
    """degree-2 complex dict -> [c20, Re c21, Im c21, Re c22, Im c22]"""
    return np.array([c[(2, 0)].real, c[(2, 1)].real, c[(2, 1)].imag, c[(2, 2)].real, c[(2, 2)].imag])
