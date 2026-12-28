"""Independent check of Eq. (12) in Appelbaum, Peled, Aronescu, Energies 2024, 17, 5089.

Eq. (12) (Sec. 2.4, gamma_C = 0, gamma_W = 90 deg, west wall):
    Lwsh = Hw * |sin(gS) / tan(a)| - R
Here a point at height z, at horizontal distance R east of a vertical north-south wall
of height Hw (wall much longer than the field), is tested by casting a ray toward the sun
and intersecting it with the wall rectangle {x = 0, 0 <= z <= Hw, |y| <= Y}.
Axes: x east, y north, z up.  Solar azimuth gS from south, positive toward west.
Also checks Eq. (20) (general wall azimuth gW, distance R measured along east-west).
Pure numpy; fixed seed; run: python wall_ray_check.py
"""
import numpy as np

rng = np.random.default_rng(20241016)
N = 2_000_000
Y = 1e7      # half-length of the wall (effectively infinite)
TOL = 1e-9   # samples whose margin is within TOL of a boundary are dropped


def sun_vec(a, gS):
    return np.stack([-np.cos(a) * np.sin(gS), -np.cos(a) * np.cos(gS), np.sin(a)])


def ray_hits_wall(P, s, Hw, gW):
    """Generic ray / vertical-rectangle intersection.
    Wall: vertical plane through the origin whose horizontal unit normal has
    azimuth gW (from south, west positive); the wall is the strip 0<=z<=Hw in it."""
    n = np.stack([-np.sin(gW), -np.cos(gW), np.zeros_like(gW)])  # points toward azimuth gW
    u = np.stack([np.cos(gW), -np.sin(gW), np.zeros_like(gW)])   # horizontal, along the wall
    sn = np.sum(s * n, axis=0)
    Pn = np.sum(P * n, axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = -Pn / sn
    X = P + t * s
    zq = X[2]
    along = np.sum(X * u, axis=0)
    hit = (np.abs(sn) > 1e-15) & (t > 0) & (zq >= 0) & (zq <= Hw) & (np.abs(along) <= Y)
    margin = np.minimum.reduce([np.abs(zq - Hw), np.abs(zq), np.abs(t)])
    return hit, margin


def sample(N):
    a = rng.uniform(np.radians(0.5), np.radians(89.5), N)
    gS = rng.uniform(-np.pi, np.pi, N)
    Hw = rng.uniform(0.5, 10.0, N)
    R = rng.uniform(0.01, 30.0, N)
    return a, gS, Hw, R


def report(name, mask_valid, pred, truth):
    m = mask_valid
    mism = int(np.sum(pred[m] != truth[m]))
    print(f"{name}: n={int(m.sum())}, truth_shaded={int(truth[m].sum())}, "
          f"pred_shaded={int(pred[m].sum())}, mismatches={mism}")
    return mism


a, gS, Hw, R = sample(N)
s = sun_vec(a, gS)
gW90 = np.full(N, np.pi / 2)
L12 = Hw * np.abs(np.sin(gS) / np.tan(a)) - R          # Eq. (12) as printed
L12s = Hw * np.sin(gS) / np.tan(a) - R                 # signed version (no |.|)
facing = np.sin(gS) > 0                                # sun on the wall (west) side

print("== A. ground points z = 0, west wall (gW = 90 deg) ==")
P0 = np.stack([R, np.zeros(N), np.zeros(N)])
hit0, mar0 = ray_hits_wall(P0, s, Hw, gW90)
ok = (mar0 > TOL) & (np.abs(L12) > TOL)
report("A1 Eq.(12) L>0 vs ray, sun facing wall (sin gS>0)", ok & facing, L12 > 0, hit0)
report("A2 Eq.(12) L>0 vs ray, sun behind wall (sin gS<0)", ok & ~facing, L12 > 0, hit0)
report("A3 signed L>0 vs ray, all azimuths", ok, L12s > 0, hit0)
report("A4 [sin gS>0 and Eq.(12) L>0] vs ray, all azimuths", ok, facing & (L12 > 0), hit0)
# grazing: sun azimuth exactly along the wall (gS = 0 or 180 deg)
for g in (0.0, np.pi):
    gg = np.full(1000, g)
    aa = rng.uniform(0.1, 1.5, 1000)
    hh = rng.uniform(1, 5, 1000)
    rr = rng.uniform(0.01, 5, 1000)
    hg, _ = ray_hits_wall(np.stack([rr, np.zeros(1000), np.zeros(1000)]), sun_vec(aa, gg), hh,
                          np.full(1000, np.pi / 2))
    Lg = hh * np.abs(np.sin(gg) / np.tan(aa)) - rr
    print(f"A5 grazing gS={np.degrees(g):.0f} deg: ray hits={int(hg.sum())}/1000, "
          f"Eq.(12) L>0 count={int((Lg > 0).sum())}, max L={Lg.max():.3e}")

print("== B. elevated points z > 0, west wall ==")
z = rng.uniform(0.05, 0.95, N) * Hw
Pz = np.stack([R, np.zeros(N), z])
hitz, marz = ray_hits_wall(Pz, s, Hw, gW90)
Lz = (Hw - z) * np.sin(gS) / np.tan(a) - R
okz = (marz > TOL) & (np.abs(L12) > TOL) & (np.abs(Lz) > TOL)
report("B1 Eq.(12) L>0 vs ray, facing, z>0", okz & facing, L12 > 0, hitz)
report("B2 control: (Hw-z) sin gS/tan a - R > 0 vs ray, facing, z>0", okz & facing, Lz > 0, hitz)
mm = okz & facing & ((L12 > 0) != hitz)
print("B3 all B1 mismatches are false 'shaded' by Eq.(12):",
      bool(np.all((L12 > 0)[mm] & ~hitz[mm])))
# one explicit example
ex = dict(Hw=3.0, R=2.0, z=2.0, a=np.radians(30.0), gS=np.radians(60.0))
Pex = np.array([[ex["R"]], [0.0], [ex["z"]]])
hex_, _ = ray_hits_wall(Pex, sun_vec(np.array([ex["a"]]), np.array([ex["gS"]])),
                         np.array([ex["Hw"]]), np.array([np.pi / 2]))
print("B4 example Hw=3 m, R=2 m, z=2.0 m, a=30 deg, gS=60 deg: Eq.(12) L =",
      round(float(ex["Hw"] * np.sin(ex["gS"]) / np.tan(ex["a"]) - ex["R"]), 6),
      "m; (Hw-z) version =",
      round(float((ex["Hw"] - ex["z"]) * np.sin(ex["gS"]) / np.tan(ex["a"]) - ex["R"]), 6),
      "m; ray hits wall:", bool(hex_[0]))

print("== C. Eq.(20), general wall azimuth, ground points, R along east-west ==")
gW = rng.uniform(np.radians(20), np.radians(160), N)
Pg = np.stack([R, np.zeros(N), np.zeros(N)])   # wall passes through origin; point R east of it
hitg, marg = ray_hits_wall(Pg, s, Hw, gW)
L20 = Hw * np.abs(np.cos(gS - gW) / (np.tan(a) * np.sin(gW))) - R
fac20 = np.cos(gS - gW) > 0                    # sun on the side the wall normal points to
okg = (marg > TOL) & (np.abs(L20) > TOL)
report("C1 [cos(gS-gW)>0 and Eq.(20) L>0] vs ray", okg, fac20 & (L20 > 0), hitg)
report("C2 Eq.(20) L>0 alone vs ray (sun behind wall included)", okg, L20 > 0, hitg)
