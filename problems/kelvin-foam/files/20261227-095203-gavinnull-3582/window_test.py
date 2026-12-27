"""Independent falsification test of
   sum_i H^2(dP_i ∩ int Q) >= s|Q| - c A(Q),  s=5.1326, c=270/143
on unit-volume convex tilings (cubes, truncated octahedra, hexagonal prisms,
thin slabs) with random box windows (random size, aspect, rotation, offset).
Reports min over windows of (LHS - s|Q|)/A(Q); must be >= -c."""
import itertools, sys
import numpy as np

s, c = 5.1326, 270/143
rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)

def clip_poly(poly, n, d):
    """clip polygon (k,3) to half-space n.x <= d"""
    out = []
    k = len(poly)
    for i in range(k):
        a, b = poly[i], poly[(i+1) % k]
        fa, fb = n @ a - d, n @ b - d
        if fa <= 0: out.append(a)
        if fa * fb < 0:
            t = fa / (fa - fb); out.append(a + t*(b-a))
    return np.array(out) if out else np.zeros((0, 3))

def area(poly):
    if len(poly) < 3: return 0.0
    a = np.zeros(3)
    for i in range(1, len(poly)-1):
        a += np.cross(poly[i]-poly[0], poly[i+1]-poly[0])
    return 0.5*np.linalg.norm(a)

def faces_from_halfspaces(N, D):
    """faces of polytope {x: N x <= D} (bounded); returns list of polygons"""
    faces = []
    m = len(N)
    for i in range(m):
        n = N[i]; u = np.cross(n, [1, 0.3, 0.7]); u /= np.linalg.norm(u); v = np.cross(n, u)
        p0 = n*D[i]/(n@n)
        R = 1e3
        poly = np.array([p0+R*(u+v), p0+R*(-u+v), p0+R*(-u-v), p0+R*(u-v)])
        for j in range(m):
            if j != i:
                poly = clip_poly(poly, N[j], D[j])
                if len(poly) == 0: break
        if area(poly) > 1e-12: faces.append(poly)
    return faces

def make_tiling(kind):
    """returns (faces of reference cell, translation lattice basis, list of cell offsets in basis cell)"""
    if kind == 'cube':
        N = np.vstack([np.eye(3), -np.eye(3)]); D = np.full(6, 0.5)
        B = np.eye(3); offs = [np.zeros(3)]
    elif kind == 'to':
        N = []; D = []
        for i in range(3):
            e = np.zeros(3); e[i] = 1; N += [e, -e]; D += [2, 2]
        for sg in itertools.product([1, -1], repeat=3):
            N.append(np.array(sg, float)); D.append(3)
        N = np.array(N); D = np.array(D, float)
        B = np.array([[4., 0, 0], [0, 4, 0], [0, 0, 4]]); offs = [np.zeros(3), np.array([2., 2, 2])]
        sc = 32**(-1/3); D = D*sc; B = B*sc; offs = [o*sc for o in offs]
    elif kind.startswith('hex'):
        h = float(kind[3:])  # height
        # regular hexagonal prism, apothem a, area 2*sqrt3*a^2, height h, volume 1
        a = np.sqrt(1/(h*2*np.sqrt(3)))
        N = []; D = []
        for k in range(6):
            t = np.pi/3*k; N.append([np.cos(t), np.sin(t), 0]); D.append(a)
        N += [[0, 0, 1], [0, 0, -1]]; D += [h/2, h/2]
        N = np.array(N); D = np.array(D)
        B = np.array([[2*a, 0, 0], [a, np.sqrt(3)*a, 0], [0, 0, h]]); offs = [np.zeros(3)]
    elif kind.startswith('slab'):
        t = float(kind[4:]); w = np.sqrt(1/t)
        N = np.vstack([np.eye(3), -np.eye(3)]); D = np.array([w/2, w/2, t/2]*2)
        B = np.diag([w, w, t]); offs = [np.zeros(3)]
    faces = faces_from_halfspaces(N, D)
    return faces, B, offs

def random_rot():
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    a, b, cc, d = q
    return np.array([[a*a+b*b-cc*cc-d*d, 2*(b*cc-a*d), 2*(b*d+a*cc)],
                     [2*(b*cc+a*d), a*a-b*b+cc*cc-d*d, 2*(cc*d-a*b)],
                     [2*(b*d-a*cc), 2*(cc*d+a*b), a*a-b*b-cc*cc+d*d]])

def window_value(tiling, Rw, half, center):
    faces, B, offs = tiling
    Nq = np.vstack([Rw.T, -Rw.T])            # rows: normals of box faces
    Dq = np.concatenate([Rw.T @ center + half, -(Rw.T @ center) + half])
    rad = np.linalg.norm(half) + 3*max(np.linalg.norm(f, axis=1).max() for f in faces)
    Binv = np.linalg.inv(B.T)
    cc = Binv @ center; rr = int(np.ceil(rad / min(np.linalg.svd(B)[1]))) + 2
    tot = 0.0
    for ijk in itertools.product(range(-rr, rr+1), repeat=3):
        base = B.T @ (np.floor(cc) + np.array(ijk))
        for o in offs:
            t = base + o
            if np.linalg.norm(t - center) > rad: continue
            for f in faces:
                p = f + t
                for j in range(6):
                    p = clip_poly(p, Nq[j], Dq[j])
                    if len(p) == 0: break
                tot += area(p)
    vol = 8*np.prod(half)
    A = 8*(half[0]*half[1] + half[1]*half[2] + half[0]*half[2])
    return (tot - s*vol)/A, tot, vol, A

kinds = sys.argv[3].split(',') if len(sys.argv) > 3 else ['cube', 'to', 'hex1.0', 'hex0.3', 'hex3.0', 'slab0.2']
for kind in kinds:
    T = make_tiling(kind)
    best = (np.inf, None)
    for trial in range(int(sys.argv[2]) if len(sys.argv) > 2 else 300):
        L = np.exp(rng.uniform(np.log(0.3), np.log(8)))
        asp = np.exp(rng.uniform(-1.5, 1.5, size=3))
        half = 0.5*L*asp/np.prod(asp)**(1/3)
        Rw = random_rot() if rng.random() < 0.7 else np.eye(3)
        center = rng.uniform(-3, 3, size=3)
        val = window_value(T, Rw, half, center)
        if val[0] < best[0]: best = (val[0], (L, half, val))
    print(kind, 'min (LHS-s|Q|)/A =', round(best[0], 4), 'needs >=', round(-c, 4),
          'OK' if best[0] >= -c else 'VIOLATION', best[1][1].round(3), np.round(best[1][2][1:], 3))
    # large cube window bulk density check
    v = window_value(T, random_rot(), np.full(3, 4.0), rng.uniform(-1, 1, 3))
    print('   bulk density estimate L=8:', round(v[1]/v[2], 4))
