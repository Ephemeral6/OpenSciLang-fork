"""Read Yao & Hussain Zenodo 22769112 profiles plus OpenTurbulence snapshots."""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys
import zipfile

import numpy as np

import surfaces as S

LABEL = {5300: "180", 19000: "550", 37700: "1K", 83000: "2K", 240000: "5K"}
RETAU = dict(zip(LABEL, (181, 549, 998, 2001, 5197)))
HASH = {
    "180": "f458fe6f0c3c2b3eba5588b17580b8d5",
    "550": "3e392be4baef83cdd293771a2e825ebf",
    "1K": "3727a2aa85549205fc22750ba78f37ca",
    "2K": "4b3781345a85d3696520531bfaaf4083",
    "5K": "bd59ab53104c80bc876759372d8fab2e"
}


def save(out, name, rows):
    assert rows
    with (out / (name + ".csv")).open("w", newline="", encoding="utf8") as h:
        writer = csv.DictWriter(h, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def profile(directory, re):
    c = LABEL[re]
    path = directory / f"Retau_{c}.zip"
    md = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as h:
        for chunk in iter(lambda: h.read(1<<20), b""):
            md.update(chunk)
    assert md.hexdigest() == HASH[c]
    with zipfile.ZipFile(path) as z:
        p, m = (np.loadtxt(io.BytesIO(z.read(f"PIPE_Re{c}_{k}.dat")))
                for k in ("RMS", "MEAN"))
    assert np.array_equal(p[:, :3], m[:, :3]) and p.shape[1] == 9
    assert np.isfinite(p).all() and np.all(p[1:, 3:6] > 0)
    T = np.median(p[1:, 2]/p[1:, 1])
    win = (p[:, 2] >= 5) & (p[:, 2] <= 40)
    j = int(np.argmax(np.where(win, p[:, 5], -np.inf)))
    if re in S.INDEX:
        assert S.INDEX[re] == j
    return p, m, T, win, j


def read_surface(root, re, i, j, p, manifest):
    sub = root / str(re) / S.fname(i)[:-3]
    info = json.loads((sub/"header.json").read_text(encoding="utf8"))
    h,t,n = S.GRID[re]
    assert tuple(info["shape"]) == (h,t,n)
    radius = float(info["r"][h-1-j])
    deviation = float(max(abs(np.array(info["r"])[::-1] - p[:, 0])))
    assert deviation < 1e-7
    header = hashlib.sha256()
    for k in ("r", "th", "z"):
        header.update(np.asarray(info[k],dtype="<f4").tobytes())
    v = np.empty((3,t-1,n),dtype=float)
    for q,key in enumerate(S.COMP):
        raw = (sub/f"{key}_{j}.f32").read_bytes()
        x = np.frombuffer(raw, dtype="<f4").reshape(t,n)
        repeat = float(np.max(abs(x[0]-x[-1])))
        assert np.isfinite(x).all() and repeat < 1.e-5
        pos = info["offsets"][key]+(h-1-j)*t*n*4
        manifest.append(dict(Reb=re, file=S.fname(i), dataset="fields/"+key,
                             radius_id0=h-1-j, wall_id0=j, radius=radius,
                             radius_max_error=deviation, endpoint_max_error=repeat,
                             grid_sha256=header.hexdigest(), offset0=pos, nbytes=len(raw),
                             slab_sha256=S.digest(raw)))
        v[q] = x[:-1]
    return v


def six(c):
    """rr tt zz rt rz tz, in this order."""
    return np.array([c[0,0], c[1,1], c[2,2], c[0,1], c[0,2], c[1,2]])


def matrix(x):
    a,b,c,d,e,f = x
    return np.array([[a,d,e],[d,b,f],[e,f,c]])


def correlation(C):
    norm = np.sqrt(np.diag(C))
    assert np.all(norm>0)
    return C/np.outer(norm,norm)


def moments(v):
    """Input shape (3, t, z). Return population covariance at one time."""
    a = v.reshape((3,-1))
    mu = a.mean(axis=1)
    a -= mu[:,None]
    cov = (a @ a.T)/a.shape[1]
    return mu, cov


def pool(mu, covs):
    mean = mu.mean(axis=0)
    x = mu - mean
    C = covs.mean(axis=0)
    B = (x.T @ x) / len(mu)
    return mean, C, B


def record(re, group, mu, cov):
    diag = np.diag(cov)
    rho = correlation(cov)
    return dict(Reb=re, group=group, ur=mu[0], ut=mu[1], uz=mu[2],
                rr=diag[0], tt=diag[1], zz=diag[2], rt=cov[0,1],
                rz=cov[0,2], tz=cov[1,2], rho_rt=rho[0,1], rho_rz=rho[0,2],
                rho_tz=rho[1,2], min_eig_correlation=np.linalg.eigvalsh(rho)[0])


def checks():
    # Rank two, with perfect linear dependence in one pair.
    a = np.array([[1., -1., 1., -1.], [1., 1., -1., -1.], [-2., 2., -2., 2.]])
    plus = np.array([[100.], [0.], [-20.]])
    m, cov = moments((a+plus).copy())
    assert np.array_equal(six(cov), [1,1,4,0,-2,0])
    assert np.array_equal(m, plus.ravel())
    bad = six(cov)
    bad[3] = bad[1]
    assert np.linalg.eigvalsh(matrix(bad))[0] < 0
    q, d = moments((a-plus).copy())
    m0, C, B = pool(np.array([m,q]), np.array([cov,d]))
    mu, full = moments(np.column_stack([a+plus,a-plus]))
    np.testing.assert_allclose(C+B, full, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(mu, m0)
    assert B[0,0] == 10000 and B[2,2] == 400


def run(raw, zen, out, cases):
    checks()
    out.mkdir(parents=True,exist_ok=True)
    manifest, frames, parts, info = [], [], [], []
    for re in cases:
        p, m, T, win, j = profile(zen, re)
        mu0, C0 = m[j, 3:6], matrix(p[j, 3:9])
        frames.append(record(re, "profile", mu0, C0))
        n_t = S.GRID[re][1]-1
        n_z = S.GRID[re][2]
        moments_list = []
        row = dict(Reb=re, ReTau=RETAU[re], T=T, u_plus_scale=T/re,
                   j_wall0=j, yplus=p[j,2], r=p[j,0], n_t=n_t, n_z=n_z)
        for i in S.indices(raw,re):
            data = read_surface(raw, re, i, j, p, manifest)
            data /= T/re
            mean, cov = moments(data)
            del data
            moments_list.append((mean,cov))
            frames.append(record(re, S.fname(i), mean, cov))
        means, covs = [np.stack(a) for a in zip(*moments_list)]
        center,C,B = pool(means,covs)
        both = C+B
        frames.append(record(re, "within", center, C))
        frames.append(record(re, "pooled", center, both))
        row.update(frames=len(means), samples=len(means)*n_t*n_z,
                   mean_uz_solver=center[2]*T/re,
                   target_uz_solver=mu0[2]*T/re,
                   laminar=1-p[j,0]**2,
                   zz_difference=both[2,2]-C0[2,2],
                   rt_minus_tt=C0[0,1]-C0[1,1],
                   min_zz=covs[:,2,2].min(), max_zz=covs[:,2,2].max())
        info.append(row)
        for k,key in enumerate(("rr","tt","zz","rt","rz","tz")):
            target = six(C0)[k]
            vals = np.array([six(cov)[k] for cov in covs])
            parts.append(dict(Reb=re, component=key, profile=target,
                              within=six(C)[k], between=six(B)[k], pooled=six(both)[k],
                              frame_min=vals.min(), frame_max=vals.max(),
                              frame_std=vals.std(ddof=1)))
        print(re,len(means),six(both),flush=True)
    assert len({m["slab_sha256"] for m in manifest}) == len(manifest)
    save(out, "ranges", manifest)
    save(out, "moments", frames)
    save(out, "decomposition", parts)
    save(out, "conditions", info)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    run(*map(Path,sys.argv[1:4]), list(map(int,sys.argv[4:])) or sorted(S.SIZE))
