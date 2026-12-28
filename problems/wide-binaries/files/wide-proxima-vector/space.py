"""Coordinate and two-body conventions. Use kau, kyr, km/s and solar masses."""
import csv
from pathlib import Path

import numpy as np

TAU = 2*np.pi
PC = 648/np.pi  # kau/pc
AU = 149597870.7
YEAR = 31557600.
K = AU/YEAR  # km/s per kau/kyr
GM = 1.3271244e11/AU/K**2/1000  # kau^3 / kyr^2 per nominal solar mass
# ICRS to Galactic, Gaia DR3 documentation 4.1.7 Eq. 4.62
GAL = np.array([[-.0548755604162154, -.8734370902348850, -.4838350155487132],
                [ .4941094278755837, -.4448296299600112,  .7469822444972189],
                [-.8676661490190047, -.1980763734312015,  .4559837761750669]])
assert np.max(abs(GAL.T @ GAL - np.eye(3))) < 1e-14
# Kervella et al. arXiv:1611.03495v3 Table 2 and sect. 3.2
AB = np.deg2rad([(14+39/60+40.2068/3600)*15, -(60+50/60+13.673/3600)])
PROX = np.deg2rad([(14+29/60+47.7474/3600)*15, -(62+40/60+52.868/3600)])
T2 = np.array([*AB, 747.17, -3619.9, 693.8, -22.332,
               *PROX, 768.77, -3773.8, 770.5, -22.204, 2.165])
MAS = np.deg2rad(1/3600000)
T2ERR = np.array([25*MAS/np.cos(AB[1]), 19*MAS, .61, 3.9, 3.9, .005,
                  1.3*MAS/np.cos(PROX[1]), 1.5*MAS, .37, .4, 2., .032, .008])
# Table B.1 and sect. 3.2
B1 = np.array([-.05622*PC, -.00198*PC, -.02785*PC, -.099, .173, .187, 2.165])
B1ERR = np.array([.00089*PC, .00089*PC, .00002*PC, .038, .027, .016, .008])
OBS = (np.cos(AB[1]), np.sin(AB[1]))
TIMES = np.arange(11)*40.


def write(path, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def basis(ra, dec):
    s, c, p, q = np.sin(ra), np.cos(ra), np.sin(dec), np.cos(dec)
    return (np.stack([c*q, s*q, p], axis=-1),
            np.stack([-s, c, 0*s], axis=-1),
            np.stack([-p*c, -p*s, q], axis=-1))


def star(table, offset=0., change_v=True):
    a, d, par, ma, md, rv = np.asarray(table).T
    r = basis(a+offset*460*MAS/np.cos(d), d-offset*90*MAS)
    n, east, north = r if change_v else basis(a, d)
    h = (PC*1000/par)[..., None]*r[0]
    v = rv[..., None]*n+(K/par)[..., None]*(ma[..., None]*east+md[..., None]*north)
    return h @ GAL.T, v @ GAL.T


def observed(table=T2, offset=1., change_v=True):
    a, u = star(table[..., :6])
    b, v = star(table[..., 6:12], offset, change_v)
    return np.concatenate([b-a, v-u, table[..., 12:]], axis=-1)


SUN_AB = star(T2[:6])[0]


def sky(xyz, jac=False):
    q = (xyz + SUN_AB) @ GAL
    x, y, z = q.T
    ra = np.arctan2(y, x) % TAU
    dec = np.arctan2(z, np.hypot(x, y))
    angles = np.rad2deg(np.stack([(ra-AB[0])*OBS[0], dec-AB[1]], axis=-1))
    if not jac:
        return angles
    _, east, north = basis(ra, dec)
    d = np.linalg.norm(q, axis=-1)
    D = np.stack([east*(OBS[0]/np.cos(dec))[..., None], north], axis=-2)
    return angles, np.rad2deg(D @ GAL.T/d[..., None, None])


def arrow(state):
    q = (SUN_AB + state[:3]) @ GAL
    a = np.arctan2(q[1], q[0])
    d = np.arctan2(q[2], np.hypot(q[0], q[1]))
    _, east, north = basis(a, d)
    v = state[3:6] @ GAL
    return np.rad2deg(np.arctan2(north @ v, -east @ v))


def rays(points):
    a = np.deg2rad(points[:, 0])/OBS[0]+AB[0]
    d = np.deg2rad(points[:, 1])+AB[1]
    return basis(a, d)[0] @ GAL.T


def elements(state):
    r, v, mu = state[:3], state[3:6]/K, state[6]*GM
    d = np.linalg.norm(r)
    a = d/(2-d*(v @ v)/mu)
    assert a > 0
    P = TAU*np.sqrt(a**3/mu)
    es, ec = (r @ v)/np.sqrt(a*mu), 1-d/a
    E, e = np.arctan2(es, ec) % TAU, np.hypot(es, ec)
    h = np.cross(r, v)
    ev = np.cross(v, h)/mu-r/d
    j = np.linalg.norm(h)
    U = ev/np.linalg.norm(ev)
    V = np.cross(h, U)/j
    return a, P, e, E, U, V


def propagate(state, t=TIMES):
    a, P, e, E, U, V = elements(state)
    M = E-e*np.sin(E)+t*TAU/P
    L, H = M-e, M+e
    for _ in range(55):
        x = (L+H)/2
        low = x-e*np.sin(x) < M
        L, H = np.where(low, x, L), np.where(low, H, x)
    c, s = np.cos(x), np.sin(x)
    q = V*np.sqrt(1-e*e)
    r = a*((c-e)[:, None]*U+s[:, None]*q)
    v = (K*a*TAU/P/(1-e*c))[:, None]*(c[:, None]*q-s[:, None]*U)
    return r, v


def record(label, s):
    a, P, e, E, _, _ = elements(s)
    nu = np.arctan2(np.sqrt(1-e*e)*np.sin(E), np.cos(E)-e) % TAU
    return dict(model=label, X_pc=s[0]/PC, Y_pc=s[1]/PC, Z_pc=s[2]/PC,
                U_kms=s[3], V_kms=s[4], W_kms=s[5], mass_eff=s[6],
                dot_pc_kms=(s[:3] @ s[3:6])/PC, speed_kms=np.linalg.norm(s[3:6]),
                west_to_north_deg=arrow(s), a_kau=a, P_kyr=P, e=e, E_deg=np.rad2deg(E),
                nu_deg=np.rad2deg(nu), T_kyr=P*(1-(E-e*np.sin(E))/TAU))
