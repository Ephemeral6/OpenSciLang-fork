"""Assembly audit of Bai's two-atoms-per-cell proof (record f-6 draft).

Part 1 (exact, Fractions): every interface inequality between the pieces
  ab57/179a (separation), eaa3 (compactness, convexity), 79ae (small gaps),
  0d11 (six-coordinate cover), ce06 (two-gap comparison), e2e9 (ABAB support).
  The numbers are copied from those records; the script only checks that they
  chain together as Bai's Conclusion needs.

Part 2 (floating point, NOT a proof): routing control.  Random two-site
  crystals Lambda u (Lambda + t), given by scrambled bases (random unimodular
  change, random rotation, random lattice shift of t, random sign of t), are
  reduced with Bai's conventions (u shortest, v shortest independent,
  u.v >= 0, Lambda = P + Z(s,H), 0 <= h <= H/2, q = s - p, h' = H - h,
  representative of each step in the triangle 0,u,v).  Energies are computed
  with the Ewald routine `sums` of problems/crystals/tools/crystal.py.  For each
  crystal the script checks the consequences that the proven chain implies:
    -E > 8.61    => min sq. distance > 0.72, b < 1.95, max(h,h') < 1.30
    -E > 8.6110  => additionally h > 0.54, h,h' in [0.62,0.90],
                    at least one step local in Bai's sense
    h <= 0.54 (with the above compactness)  => -E < 8.5   (79ae)
    one step local and h,h' in [0.62,0.90] =>
        E >= (E_B(p,h)+E_B(q,h'))/2  (ce06)  and  E_B >= e_HCP for local steps (e2e9)
  Negative control: the same checks with the lattice reduction skipped
  (u, v taken from the scrambled basis) must report violations.

Usage: python3 assembly_check.py exact
       python3 assembly_check.py route NSAMPLES SEED NPROC   (needs crystal.py next to it)
"""
import sys, math, random, itertools
from fractions import Fraction as Fr


def exact_part():
    ok = True

    def chk(name, cond):
        nonlocal ok
        ok = ok and bool(cond)
        print(("PASS " if cond else "FAIL ") + name)

    q = Fr
    # thresholds of the conclusion
    T_main = q(86110, 10000)          # Bai: crystals with E < -8.6110
    T_glob = q(861, 100)              # separation / compactness hypotheses -E > 8.61
    e_hcp_hi = q(-8611070, 10 ** 6)   # e_HCP = -8.611070... (lj-hcp-profile); upper end used: e_HCP < -8.611070 + 1e-6
    e_hcp_hi = e_hcp_hi + q(1, 10 ** 6)
    chk("-E > 8.6110 implies -E > 8.61 (hypotheses of ab57/eaa3/79ae/0d11 apply)", T_main > T_glob)
    # separation (ab57: Bai's f; 179a: own f, N<=2 threshold 19/25) gives sq. distances > 0.72
    chk("179a threshold 19/25 >= 18/25 used downstream", q(19, 25) >= q(18, 25))
    chk("ab57: 2E >= -17.22 contradiction uses 17.22 = 2*8.61", q(1722, 100) == 2 * T_glob)
    # compactness (eaa3): -E > 8.61 => b < 1.95, max(h,h') < 1.30 (also 1.84, 1.20)
    chk("eaa3 wide max bound 16.29252652 < 17.22", q(1629252652, 10 ** 8) < q(1722, 100))
    chk("eaa3 tall max bound 16.42070087 < 17.22", q(1642070087, 10 ** 8) < q(1722, 100))
    chk("eaa3 tall case covers b <= 2, wide covers b >= 1.95: no b gap", q(195, 100) <= 2)
    chk("compactness b < 1.95 inside 0d11 domain b <= 2 and 79ae domain b <= 2", q(195, 100) <= 2)
    chk("compactness max(h,h') < 1.30 inside 0d11 domain h <= 1.35", q(130, 100) <= q(135, 100))
    chk("compactness h' < 1.30 inside 79ae domain h' <= 1.30", q(130, 100) <= q(130, 100))
    # small gaps (79ae): -2E < 17.222 (and < 17.0) on h <= 0.54
    chk("79ae max excluded bound 17.221988847 < 17.222", q(17221988847, 10 ** 9) < q(17222, 1000))
    chk("79ae threshold 17.222 = 2*8.611 <= 2*8.6110", q(17222, 1000) <= 2 * T_main)
    chk("small-gap domain h <= 0.54 meets 0d11 domain h >= 0.54 (closed, no gap)", q(54, 100) >= q(54, 100))
    # separable majorant (eaa3 A): needs both gaps >= 0.54 so 2h, 2h', h+h' >= 1.08
    chk("2*0.54 = 1.08", 2 * q(54, 100) == q(108, 100))
    chk("1.08^6 > 11/10 (10L^-6 - 11L^-12 > 0 at L = 1.08)", q(108, 100) ** 6 > q(11, 10))
    # six-coordinate cover (0d11)
    chk("0d11 initial box: d,e,f <= 1.35^2 + c <= 1.8225 + 4 < 6", q(135, 100) ** 2 + 4 < 6)
    chk("0d11 z-range [0.2916, 1.8225] = [0.54^2, 1.35^2]", q(54, 100) ** 2 == q(2916, 10 ** 4) and q(135, 100) ** 2 == q(18225, 10 ** 4))
    chk("0d11 h-window [0.62,0.90] <-> z in [0.3844, 0.81]", q(62, 100) ** 2 == q(3844, 10 ** 4) and q(90, 100) ** 2 == q(81, 100))
    avg_out = (q(8571, 1000) + q(865, 100)) / 2
    chk("height outside window: (8.571+8.65)/2 = 8.6105 < 8.6110", avg_out == q(86105, 10 ** 4) and avg_out < T_main)
    chk("both steps nonlocal: average < 8.611 <= 8.6110", q(8611, 1000) <= T_main)
    # two-gap comparison (ce06) domain = what the conclusion supplies
    chk("ce06 slabs b0 = 0.855 + 0.177 j/6 cover [0.855, 1.032]", q(855, 1000) + q(177, 1000) == q(1032, 1000))
    chk("ce06 worst slab c_S >= 0.04421 > 0, c_D >= 0.70220 > 0", q(4421, 10 ** 5) > 0 and q(70220, 10 ** 5) > 0)
    # ABAB support (e2e9)
    Xs_tri = (q(9433730, 10 ** 7), q(89, 10 ** 6)), (q(9431961, 10 ** 7), q(15, 10 ** 5))
    Xs_sq = (q(94329503, 10 ** 8), q(35, 10 ** 8))
    r = q(9, 100)
    inside = True
    for (cen, rad) in list(Xs_tri) + [Xs_sq]:
        inside = inside and (cen + rad - r <= q(855, 1000)) and (cen - rad + r >= q(1032, 1000))
    chk("e2e9 local box [0.855,1.032]^6 inside X* + [-0.09,0.09]^6 (both charts, centres a*,d*)", inside)
    tri_trial_hi = q(-861106148, 10 ** 8) + q(19, 10 ** 6)
    chk("e2e9 ideal-ratio HCP trial upper end -8.61104248 < -8.6110 (so E_* < -8.6110)", tri_trial_hi < -T_main)
    sq_lo = q(-86101919, 10 ** 7) - q(19, 10 ** 6)
    chk("e2e9 square reference lower end -8.6102109 > -8.6104 > -8.6110", sq_lo > q(-86104, 10 ** 4) > -T_main)
    chk("nonlocal step: E_B >= -B > -8.611 > e_HCP", q(-8611, 1000) > e_hcp_hi)
    print("EXACT PART:", "ALL PASS" if ok else "SOME FAIL")
    return ok


# ---------------------------------------------------------------- routing control
import numpy as np

BOX = (0.855, 1.032)
E_HCP = -8.61107045937138560  # lj-hcp-profile


def energy(cell, atoms_cart):
    import crystal
    cell = [list(map(float, v)) for v in cell]
    M = np.array(cell).T
    fr = [list(np.linalg.solve(M, np.array(p))) for p in atoms_cart]
    a12, a6 = crystal.sums(cell, fr)
    return a12 - 2 * a6


def rand_rot(rng):
    A = rng.normal(size=(3, 3))
    Q, R = np.linalg.qr(A)
    return Q * np.sign(np.diag(R))


def rand_unimod(rng, k=6):
    M = np.eye(3, dtype=int)
    for _ in range(k):
        i, j = rng.choice(3, 2, replace=False)
        E = np.eye(3, dtype=int)
        E[i, j] = rng.integers(-2, 3)
        M = E @ M
    if rng.random() < 0.5:
        M[0] *= -1
    return M


def lll(B, delta=0.75):
    B = [np.array(b, float) for b in B]
    n = len(B)
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            Bs = gs(B)
            mu = np.dot(B[k], Bs[j]) / np.dot(Bs[j], Bs[j])
            if abs(mu) > 0.5:
                B[k] = B[k] - round(mu) * B[j]
        Bs = gs(B)
        mu = np.dot(B[k], Bs[k - 1]) / np.dot(Bs[k - 1], Bs[k - 1])
        if np.dot(Bs[k], Bs[k]) >= (delta - mu * mu) * np.dot(Bs[k - 1], Bs[k - 1]):
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(k - 1, 1)
    return np.array(B)


def gs(B):
    out = []
    for b in B:
        v = b.copy()
        for o in out:
            v -= np.dot(b, o) / np.dot(o, o) * o
        out.append(v)
    return out


def reduce_bai(B, t, skip_reduction=False):
    """Bai's plane coordinates of Lambda u (Lambda+t); B rows = basis of Lambda."""
    L = lll(B)
    vecs = [i * L[0] + j * L[1] + k * L[2] for i, j, k in itertools.product(range(-3, 4), repeat=3) if (i, j, k) != (0, 0, 0)]
    vecs.sort(key=lambda x: np.dot(x, x))
    if skip_reduction:
        u, v = B[0], B[1]
    else:
        u = vecs[0]
        v = next(x for x in vecs if np.linalg.norm(np.cross(u, x)) > 1e-9 * np.dot(x, x))
    if np.dot(u, v) < 0:
        v = -v
    nrm = np.cross(u, v)
    area = np.linalg.norm(nrm)
    nhat = nrm / area
    vol = abs(np.linalg.det(B))
    H = vol / area
    G = np.array([[u @ u, u @ v], [u @ v, v @ v]])
    a, b, m = G[0, 0], G[1, 1], G[0, 1]
    c = a + b - 2 * m

    def plane_coords(x):
        rhs = np.array([x @ u, x @ v])
        return np.linalg.solve(G, rhs)
    # vertical generator w with height H (Lambda = P + Z w)
    if skip_reduction:
        best = B[2] if B[2] @ nhat > 0 else -B[2]
    else:
        best = next((w for w in vecs if abs(w @ nhat - H) < 1e-7 * H), None)
    if best is None:
        raise RuntimeError("no generator found")
    s2 = plane_coords(best - (best @ nhat) * nhat)
    # 0 <= h <= H/2: reindex by a lattice translation, else use x -> -x (t -> -t)
    tt = t - math.floor((t @ nhat) / H) * best
    if (tt @ nhat) > H / 2:
        tt = -t
        tt = tt - math.floor((tt @ nhat) / H) * best
    h = tt @ nhat
    hp = H - h
    p2 = plane_coords(tt - h * nhat)
    q2 = s2 - p2
    return dict(u=u, v=v, a=a, b=b, c=c, m=m, H=H, h=h, hp=hp, p=p2, q=q2, s=s2, nhat=nhat, w=best)


def tri_rep(p2):
    x, y = p2[0] % 1.0, p2[1] % 1.0
    if x + y > 1:
        x, y = 1 - x, 1 - y
    return x, y


def chart(R, p2, h):
    a, b, c, m = R["a"], R["b"], R["c"], R["m"]
    x, y = tri_rep(p2)
    G = np.array([[a, m], [m, b]])

    def sq(dx, dy):
        d = np.array([dx, dy])
        return d @ G @ d
    d = h * h + sq(x, y)
    e = h * h + sq(x - 1, y)
    f = h * h + sq(x, y - 1)
    g = h * h + sq(x - 1, y - 1)
    tri = (a, b, c, d, e, f)
    squ = (a, b, d, e, f, g)
    lo, hi = BOX

    def margin(X):
        return min(min(xx - lo, hi - xx) for xx in X)
    return max(margin(tri), margin(squ)), (x, y)


def reduce_t(L, t):
    co = np.linalg.solve(L.T, t)
    return t - np.round(co) @ L


def min_sqdist(B, t):
    L = lll(B)
    t = reduce_t(L, t)
    best = 1e9
    for n in itertools.product(range(-3, 4), repeat=3):
        w = np.array(n) @ L
        for off in (np.zeros(3), t):
            x = w + off
            r2 = x @ x
            if r2 > 1e-12:
                best = min(best, r2)
    return best


def abab_energy(R, p2, h):
    u3, v3, nh = R["u"], R["v"], R["nhat"]
    cell = [u3, v3, 2 * h * nh]
    x, y = p2
    pos = x * u3 + y * v3 + h * nh
    return energy(cell, [np.zeros(3), pos])


def hcp_cell():
    side, ca = 0.97127386, 1.632763
    cell = np.array([[1, 0, 0], [0.5, math.sqrt(3) / 2, 0], [0, 0, ca]]) * side
    t = np.array([1 / 3, 1 / 3, 0.5]) @ cell
    return cell, t


def fcc_reps():
    s = 0.97127386  # nn distance near the optimum (FCC optimum is close)
    P = np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float) / math.sqrt(2) * s
    reps = []
    for k in itertools.product((0, 1), repeat=3):
        if k == (0, 0, 0):
            continue
        # index-2 sublattice {n in Z^3 : k.n even} of the FCC lattice Z^3 P
        i = k.index(1)
        I = np.eye(3)
        basis = [2 * I[i]] + [I[j] - (I[i] if k[j] else 0) for j in range(3) if j != i]
        assert abs(abs(np.linalg.det(np.array(basis))) - 2) < 1e-12
        reps.append((k, np.array(basis) @ P, I[i] @ P))
    return reps


def one_sample(args):
    kind, seed, skip = args
    rng = np.random.default_rng(seed)
    if kind.startswith("hcp"):
        eps = float(kind.split(":")[1])
        B, t = hcp_cell()
    elif kind.startswith("fcc"):
        idx, eps = kind.split(":")[1:]
        _, B, t = fcc_reps()[int(idx)]
        eps = float(eps)
    elif kind == "bai":
        # drawn in Bai's coordinates over the whole range (all branches of the case tree)
        # (rejection: up to 200 draws until all squared distances exceed 0.72)
        eps = 0.0
        small = rng.random() < 0.5
        for _ in range(200):
            a = rng.uniform(0.72, 2.0)
            b = rng.uniform(a, 2.3)
            m = rng.uniform(0, a / 2)
            u = np.array([math.sqrt(a), 0, 0])
            v = np.array([m / math.sqrt(a), math.sqrt(b - m * m / a), 0])
            h = rng.uniform(0, 0.6) if small else rng.uniform(0.5, 1.5)
            hp = h + rng.uniform(0, 1.0)
            p = rng.random() * u + rng.random() * v + np.array([0, 0, h])
            q = rng.random() * u + rng.random() * v + np.array([0, 0, hp])
            B = np.array([u, v, p + q])
            t = p
            if min_sqdist(B, t) > 0.72:
                break
    else:
        eps = 0.0
        B = rng.normal(size=(3, 3))
        B *= (1.4 / abs(np.linalg.det(B))) ** (1 / 3)
        t = rng.random(3) @ B
    B = B + eps * rng.normal(size=(3, 3))
    t = t + eps * rng.normal(size=3)
    sc = 1 + 0.5 * eps * rng.normal()
    B, t = B * sc, t * sc
    # scramble
    M = rand_unimod(rng)
    B = M @ B
    t = t + rng.integers(-2, 3, size=3) @ B
    if rng.random() < 0.5:
        t = -t
    Q = rand_rot(rng)
    B, t = B @ Q.T, Q @ t
    L = lll(B)
    E = energy(L, [np.zeros(3), reduce_t(L, t)])
    R = reduce_bai(B, t, skip_reduction=skip)
    r2 = min_sqdist(B, t)
    res = dict(kind=kind, E=E, r2=r2, a=R["a"], b=R["b"], h=R["h"], hp=R["hp"])
    viol = []
    sc_ = -E
    if sc_ > 8.61:
        if not (r2 > 0.72):
            viol.append("sep")
        if not (R["b"] < 1.95):
            viol.append("b")
        if not (max(R["h"], R["hp"]) < 1.30):
            viol.append("hmax")
        if not (R["h"] <= R["hp"] + 1e-12):
            viol.append("order")
    if r2 > 0.72 and R["b"] < 1.95 and R["hp"] < 1.30 and R["h"] <= 0.54 and sc_ >= 8.5:
        viol.append("small")
    mp, _ = chart(R, R["p"], R["h"])
    mq, _ = chart(R, R["q"], R["hp"])
    res["mp"], res["mq"] = mp, mq
    win = 0.62 <= R["h"] <= 0.90 and 0.62 <= R["hp"] <= 0.90
    if sc_ > 8.6110:
        if not (R["h"] > 0.54):
            viol.append("gap054")
        if not win:
            viol.append("window")
        if not (mp >= 0 or mq >= 0):
            viol.append("local")
    res["twogap"] = None
    # ce06 domain: reduced basis, 0.855 <= a <= b <= 1.032, h,h' in [0.62,0.90] (no locality needed)
    if win and R["b"] <= 1.032 and R["a"] >= 0.855 and not skip:
        Ep = abab_energy(R, tri_rep(R["p"]), R["h"])
        Eq = abab_energy(R, tri_rep(R["q"]), R["hp"])
        res["twogap"] = E - 0.5 * (Ep + Eq)
        if res["twogap"] < -1e-8:
            viol.append("twogap")
        for (mm, Eb) in ((mp, Ep), (mq, Eq)):
            if mm >= 0 and Eb < E_HCP - 1e-8:
                viol.append("abab")
        res["EB"] = (Ep, Eq)
        res["abab"] = [Eb - E_HCP for (mm, Eb) in ((mp, Ep), (mq, Eq)) if mm >= 0]
    res["viol"] = viol
    # case of Bai's case tree that settles this crystal (for counting only)
    if r2 <= 0.72:
        res["cls"] = "separation"
    elif R["b"] >= 1.95:
        res["cls"] = "wide"
    elif R["hp"] >= 1.30:
        res["cls"] = "tall"
    elif R["h"] <= 0.54:
        res["cls"] = "small-gap"
    elif not win:
        res["cls"] = "height-outside-window"
    elif not (mp >= 0 or mq >= 0):
        res["cls"] = "both-nonlocal"
    else:
        res["cls"] = "local-two-gap"
    return res


def route(n, seed, nproc, skip=False):
    from multiprocessing import Pool
    kinds = []
    rng = random.Random(seed)
    for i in range(n):
        r = rng.random()
        if r < 0.35:
            kinds.append("hcp:%g" % rng.choice([0.0002, 0.0005, 0.001, 0.002, 0.005, 0.02]))
        elif r < 0.6:
            kinds.append("fcc:%d:%g" % (rng.randrange(7), rng.choice([0.0, 0.005, 0.01, 0.02, 0.05])))
        elif r < 0.9:
            kinds.append("bai")
        else:
            kinds.append("rand")
    jobs = [(k, seed * 100003 + i, skip) for i, k in enumerate(kinds)]
    with Pool(nproc) as pool:
        out = pool.map(one_sample, jobs, chunksize=4)
    tag = "NEGATIVE CONTROL (reduction skipped)" if skip else "MAIN"
    print("==", tag, "n =", n, "seed =", seed)
    nv = [o for o in out if o["viol"]]
    print("samples with -E > 8.61:", sum(o["E"] < -8.61 for o in out),
          " with -E > 8.6110:", sum(o["E"] < -8.6110 for o in out))
    print("violations:", len(nv))
    from collections import Counter
    print("violation types:", dict(Counter(v for o in nv for v in o["viol"])))
    for o in nv[:8]:
        print("  ", o["kind"], "E=%.7f r2=%.4f a=%.4f b=%.4f h=%.4f h'=%.4f mp=%.4f mq=%.4f" % (o["E"], o["r2"], o["a"], o["b"], o["h"], o["hp"], o["mp"], o["mq"]), o["viol"])
    deep = [o for o in out if o["E"] < -8.6110]
    if deep:
        print("among -E > 8.6110: min E = %.9f, min h = %.10f, max h' = %.10f, min max(mp,mq) = %.10f, min min(mp,mq) = %.10f" % (
            min(o["E"] for o in deep), min(o["h"] for o in deep), max(o["hp"] for o in deep),
            min(max(o["mp"], o["mq"]) for o in deep), min(min(o["mp"], o["mq"]) for o in deep)))
    tg = [o["twogap"] for o in out if o["twogap"] is not None]
    if tg:
        print("two-gap tested: %d, min E - (E_B+E_B')/2 = %.3e" % (len(tg), min(tg)))
    ab = [x for o in out if o.get("abab") for x in o["abab"]]
    if ab:
        print("local ABAB steps tested: %d, min E_B - e_HCP = %.3e" % (len(ab), min(ab)))
    print("cases:", dict(Counter(o["cls"] for o in out)))
    print("cases with -E > 8.6110:", dict(Counter(o["cls"] for o in deep)))
    print("max -E per case:", {c: round(max(-o["E"] for o in out if o["cls"] == c), 6) for c in sorted(set(o["cls"] for o in out))})
    fc = {}
    for o in out:
        if o["kind"].startswith("fcc") and o["kind"].endswith(":0"):
            fc.setdefault(o["kind"], o)
    for o in [fc[k] for k in sorted(fc)]:
        print("  exact FCC rep %s: E=%.9f a=%.4f b=%.4f h=%.4f h'=%.4f chart margins p %.4f q %.4f" % (o["kind"], o["E"], o["a"], o["b"], o["h"], o["hp"], o["mp"], o["mq"]))
    ok = not nv
    print("RESULT:", "no violation" if ok else "violations found")
    return ok


if __name__ == "__main__":
    if sys.argv[1] == "exact":
        exact_part()
    elif sys.argv[1] == "route":
        n, seed, nproc = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
        skip = len(sys.argv) > 5 and sys.argv[5] == "skip"
        route(n, seed, nproc, skip)
