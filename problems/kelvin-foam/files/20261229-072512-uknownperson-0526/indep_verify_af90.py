import json
import math
import os
import re
import time
import numpy as np
from scipy.spatial import HalfspaceIntersection, ConvexHull

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", ".."))
DIR_3954 = os.path.join(REPO, "problems", "kelvin-foam", "files", "20261226-173006-ephemeral6-3954")
DIR_AF90 = os.path.join(REPO, "problems", "kelvin-foam", "files", "20261226-181932-ephemeral6-af90")
ENTRY_AF90 = os.path.join(REPO, "problems", "kelvin-foam", "entries", "20261226-181932-ephemeral6-af90.md")


def audit_af90_tables():
    print("=== 1. AUDIT af90.md vs attachments (hess_out, summary_table, family, controls) ===")
    with open(os.path.join(DIR_AF90, "hess_out.jsonl"), "r", encoding="utf-8") as f:
        hess = [json.loads(line) for line in f if line.strip()]
    with open(os.path.join(DIR_AF90, "family_out.jsonl"), "r", encoding="utf-8") as f:
        fam = [json.loads(line) for line in f if line.strip()]
    with open(os.path.join(DIR_AF90, "family_fixG_out.jsonl"), "r", encoding="utf-8") as f:
        fixg = [json.loads(line) for line in f if line.strip()]
    with open(ENTRY_AF90, "r", encoding="utf-8") as f:
        md = f.read()

    hess_by_name = {r["name"]: r for r in hess}
    fam_by_name = {r["name"]: r for r in fam}
    fixg_by_name = {r["name"]: r for r in fixg}

    print(f"Loaded: hess={len(hess)}, family={len(fam)}, fixG={len(fixg)}")

    # Check 3n+7 and 4n+6 formulas and internal consistency in JSONLs
    formula_issues = []
    for r in hess:
        nm, n = r["name"], r["n"]
        fr = fam_by_name[nm]
        if r["tangent_dim"] - 6 != r["dof_mod_gauge"]:
            formula_issues.append(f"{nm}: tangent_dim-6 != dof_mod_gauge")
        if r["vars"] - r["rank"] != r["tangent_dim"]:
            formula_issues.append(f"{nm}: vars-rank != tangent_dim")
        if fr["flat_noVol_dim_mod_gauge"] != 4 * n + 6 or fr["family_noVol_dim_mod_gauge"] != 4 * n + 6:
            formula_issues.append(f"{nm}: noVol != 4n+6 ({fr['flat_noVol_dim_mod_gauge']}, {fr['family_noVol_dim_mod_gauge']} vs {4*n+6})")
        if fr["flat_eqVol_dim_mod_gauge"] != 3 * n + 7 or fr["family_eqVol_dim_mod_gauge"] != 3 * n + 7:
            formula_issues.append(f"{nm}: eqVol != 3n+7 ({fr['flat_eqVol_dim_mod_gauge']}, {fr['family_eqVol_dim_mod_gauge']} vs {3*n+7})")
        if fr["flat_eqVol_dim_mod_gauge"] != r["dof_mod_gauge"]:
            formula_issues.append(f"{nm}: family eqVol != hess dof_mod_gauge")
        if r["n_neg"] != 0 or r["n_small"] != 0:
            formula_issues.append(f"{nm}: n_neg={r['n_neg']}, n_small={r['n_small']}")
        if r["no_curv_n_neg"] != 5:
            formula_issues.append(f"{nm}: no_curv_n_neg={r['no_curv_n_neg']}")
    print(f"JSONL formula issues (4n+6, 3n+7, rank/tangent/dof): {formula_issues}")

    # Summary stats across all 16 JSONL rows
    max_con = max(r["max_constraint"] for r in hess)
    max_dS = max(abs(r["S"] - r["S_json"]) for r in hess)
    min_kkt = min(r["kkt_rel"] for r in hess)
    max_kkt = max(r["kkt_rel"] for r in hess)
    max_lam_shift = max(r["eig_shift_lam2"] for r in hess)
    max_h_shift = max(r["eig_shift_h"] for r in hess)
    max_gauge_t = max(r["gauge_in_tangent"] for r in hess)
    max_gauge_r = max(r["gauge_rayleigh_max"] for r in hess)
    min_sv_keep = min(r["sv_gap"][0] for r in hess)
    max_sv_drop = max(r["sv_gap"][1] for r in hess)
    max_nocurv_min = max(r["no_curv_eig_min"] for r in hess)
    min_nocurv_min = min(r["no_curv_eig_min"] for r in hess)
    all_ratios = [x for r in hess for c in r["curves"] for x in c["ratio"]]
    n_curves = sum(len(r["curves"]) for r in hess)
    max_fam_x0 = max(r["family_reproduces_x0"] for r in fam)
    max_fam_plan = max(r["family_violates_planarity"] for r in fam)
    min_fam_sv_keep = min(r["family_sv_around_rank"][0] for r in fam)
    max_fam_sv_drop = max(r["family_sv_around_rank"][1] for r in fam)

    print(f"max_constraint={max_con:.2e}, max|S-S_json|={max_dS:.2e}")
    print(f"kkt_rel range=[{min_kkt:.2e}, {max_kkt:.2e}]")
    print(f"lam_shift max={max_lam_shift:.2e}, h_shift max={max_h_shift:.2e}")
    print(f"sv_gap kept min={min_sv_keep:.4f}, dropped max={max_sv_drop:.2e}")
    print(f"gauge_in_tangent max={max_gauge_t:.2e}, gauge_rayleigh max={max_gauge_r:.2e}")
    print(f"no_curv eig_min range=[{min_nocurv_min:.4f}, {max_nocurv_min:.4f}]")
    print(f"curves n={n_curves}, ratio range=[{min(all_ratios):.5f}, {max(all_ratios):.5f}]")
    print(f"family repro_x0 max={max_fam_x0:.2e}, planarity max={max_fam_plan:.2e}, sv kept min={min_fam_sv_keep:.4f}, drop max={max_fam_sv_drop:.2e}")
    print(f"fixG drops: " + ", ".join(f"{r['name']}: {r['flat_noVol_dim_mod_gauge'] - r['family_noVol_dim_mod_gauge']}" for r in fixg))
    print(f"fixG sv kept min={min(r['family_sv_around_rank'][0] for r in fixg):.2e}, drop max={max(r['family_sv_around_rank'][1] for r in fixg):.2e}")

    # Compare af90.md main table row-by-row with hess_out.jsonl
    name_map = {
        "开尔文（对照）": "kelvin",
        "A15（对照）": "n20:Phys27",
        "Z（对照）": "n20:Phys18",
        "σ（对照）": "n20:Phys26",
        "Phys25": "n20:Phys25",
        "E11": "n20:E11",
        "N53": "n20:N53",
        "N54": "n20:N54",
        "E09": "n20:E09",
        "E06": "n20:E06",
        "N51": "n20:N51",
        "δ（MoNi）": "n20:Phys20",
        "N40": "n20:N40",
        "μ（Co₇Mo₆）": "n20:Phys14",
        "K₇Cs₆": "n20:Phys12",
        "N02": "n20:N02",
    }
    table_mismatches = []
    for line in md.splitlines():
        if line.startswith("| ") and not line.startswith("| 结构") and not line.startswith("|---"):
            parts = [p.strip() for p in line.strip("|").split("|")]
            if len(parts) == 9 and parts[0] in name_map:
                nm = name_map[parts[0]]
                r = hess_by_name[nm]
                n_md, vars_md, dof_md = int(parts[1]), int(parts[2]), int(parts[3])
                emin_md, e2_md, emax_md, nneg_md = float(parts[4]), float(parts[5]), float(parts[6]), int(parts[7])
                if n_md != r["n"]:
                    table_mismatches.append(f"{parts[0]} n: md={n_md} vs jsonl={r['n']}")
                if vars_md != r["vars"]:
                    table_mismatches.append(f"{parts[0]} vars: md={vars_md} vs jsonl={r['vars']}")
                if dof_md != r["dof_mod_gauge"]:
                    table_mismatches.append(f"{parts[0]} dof_mod_gauge: md={dof_md} vs jsonl={r['dof_mod_gauge']} (tangent_dim={r['tangent_dim']})")
                if abs(emin_md - r["eig_min"][0]) > 1e-5:
                    table_mismatches.append(f"{parts[0]} eig_min: md={emin_md} vs jsonl={r['eig_min'][0]:.5f}")
                if abs(e2_md - r["eig_min"][1]) > 1e-5:
                    table_mismatches.append(f"{parts[0]} 2nd_eig: md={e2_md} vs jsonl={r['eig_min'][1]:.5f}")
                if abs(emax_md - r["eig_max"]) > 1e-3:
                    table_mismatches.append(f"{parts[0]} eig_max: md={emax_md} vs jsonl={r['eig_max']:.4f}")
                if nneg_md != r["n_neg"]:
                    table_mismatches.append(f"{parts[0]} n_neg: md={nneg_md} vs jsonl={r['n_neg']}")
    print(f"af90.md main table mismatches vs hess_out.jsonl: {table_mismatches}")


def test_toy_control():
    print("\n=== 2. INDEPENDENT TOY NEGATIVE CONTROL (f=x3 on S^2, dup constraint) ===")
    for label, x in [("min", np.array([0.0, 0.0, -1.0])), ("max", np.array([0.0, 0.0, 1.0]))]:
        g = np.array([0.0, 0.0, 1.0])
        J = np.vstack([2 * x, 2 * x])
        lam, *_ = np.linalg.lstsq(J.T, g, rcond=1e-12)
        u, s, vt = np.linalg.svd(J, full_matrices=True)
        Z = vt[1:].T
        # Shift lam by nullspace of J.T
        null_JT = np.array([1.0, -1.0]) / math.sqrt(2.0)
        lam2 = lam + 1.37 * null_JT
        W1 = np.zeros((3, 3)) - (lam[0] + lam[1]) * 2 * np.eye(3)
        W2 = np.zeros((3, 3)) - (lam2[0] + lam2[1]) * 2 * np.eye(3)
        W0 = np.zeros((3, 3))
        e1 = np.linalg.eigvalsh(Z.T @ W1 @ Z).tolist()
        e2 = np.linalg.eigvalsh(Z.T @ W2 @ Z).tolist()
        e0 = np.linalg.eigvalsh(Z.T @ W0 @ Z).tolist()
        print(f"  toy {label}: min_norm={e1}, shifted={e2}, no_curv={e0}")


def build_periodic_foam(data, tol_frac=1e-6):
    L_ref = np.array(data["lattice_ref"], dtype=float)
    G = np.array(data["G"], dtype=float)
    frac = np.array(data["frac_sites"], dtype=float) % 1.0
    w = np.array(data["weights"], dtype=float)
    n = len(frac)
    if np.linalg.det(L_ref) < 0:
        L_ref = -L_ref
    L_final = L_ref @ G
    if np.linalg.det(L_final) < 0:
        L_final = -L_final
    scale = (n / np.linalg.det(L_final)) ** (1.0 / 3.0)
    L_ref_s = L_ref * scale
    L_final_s = L_ref_s @ G
    w_s = w * (scale ** 2)
    sites_ref = frac @ L_ref_s

    # All neighbor images {-2..2}^3
    shifts = np.array([[i, j, k] for i in range(-2, 3) for j in range(-2, 3) for k in range(-2, 3)], dtype=int)
    neighbor_pts = []
    neighbor_meta = []
    for j in range(n):
        pts = sites_ref[j] + shifts @ L_ref_s
        for idx, m in enumerate(shifts):
            neighbor_pts.append(pts[idx])
            neighbor_meta.append((j, (int(m[0]), int(m[1]), int(m[2]))))
    neighbor_pts = np.array(neighbor_pts)
    neighbor_w = np.array([w_s[j] for j, _ in neighbor_meta])

    inv_L_final = np.linalg.inv(L_final_s)
    # Vertex dedup in fractional coords of L_final_s
    v_reps_frac = []
    v_reps = []

    def get_vertex(pt_final):
        f = pt_final @ inv_L_final
        m = np.floor(f + tol_frac).astype(int)
        fr = f - m
        # Handle wrap near 1.0
        for a in range(3):
            if fr[a] >= 1.0 - tol_frac:
                fr[a] -= 1.0
                m[a] += 1
            elif fr[a] < -tol_frac:
                fr[a] += 1.0
                m[a] -= 1
        # Match existing rep considering boundary wrap
        for vid, rep_f in enumerate(v_reps_frac):
            diff = fr - rep_f
            dm = np.round(diff).astype(int)
            if np.max(np.abs(diff - dm)) < tol_frac:
                return vid, tuple((m + dm).tolist())
        vid = len(v_reps_frac)
        v_reps_frac.append(fr.copy())
        v_reps.append(fr @ L_final_s)
        return vid, tuple(m.tolist())

    # Collect unique faces
    face_map = {}
    for i in range(n):
        si = sites_ref[i]
        wi = w_s[i]
        hs_rows = []
        hs_meta = []
        for idx, (j, m) in enumerate(neighbor_meta):
            if j == i and m == (0, 0, 0):
                continue
            p = neighbor_pts[idx]
            a = 2.0 * (p - si)
            b = -(np.dot(p, p) - np.dot(si, si) - neighbor_w[idx] + wi)
            hs_rows.append([a[0], a[1], a[2], b])
            hs_meta.append((j, m))
        hs = np.array(hs_rows)
        # Ensure interior point is strictly inside
        feas = si.copy()
        assert np.all(hs[:, :3] @ feas + hs[:, 3] < -1e-12), f"site {i} not strictly interior"
        hi = HalfspaceIntersection(hs, feas)
        # Collect incident vertices for each halfspace that bounds the cell
        verts_ref = hi.intersections
        verts_final = verts_ref @ G
        # Match vertices to active halfspaces
        res = verts_ref @ hs[:, :3].T + hs[:, 3]
        for h_idx in range(len(hs_meta)):
            on_face = np.where(np.abs(res[:, h_idx]) < 1e-8)[0]
            if len(on_face) < 3:
                continue
            j, m = hs_meta[h_idx]
            # Canonical face key: ensure i <= j; if i == j ensure m > (0,0,0)
            if i > j:
                continue
            if i == j and m <= (0, 0, 0):
                continue
            pts_f = verts_final[on_face]
            # Order CCW around outward normal (from i to j)
            n_ref = hs[h_idx, :3]
            n_fin = np.linalg.inv(G) @ n_ref
            n_fin = n_fin / np.linalg.norm(n_fin)
            ctr = pts_f.mean(axis=0)
            # orthonormal basis (u, v) with u x v = n_fin
            ref = np.array([1.0, 0.0, 0.0]) if abs(n_fin[0]) < 0.8 else np.array([0.0, 1.0, 0.0])
            u = np.cross(n_fin, ref)
            u /= np.linalg.norm(u)
            v = np.cross(n_fin, u)
            rel = pts_f - ctr
            ang = np.arctan2(rel @ v, rel @ u)
            order = np.argsort(ang)
            ordered_pts = pts_f[order]
            vlist = [get_vertex(p) for p in ordered_pts]
            # Remove consecutive duplicates if any
            clean_v = []
            for vm in vlist:
                if not clean_v or vm != clean_v[-1]:
                    clean_v.append(vm)
            if len(clean_v) > 1 and clean_v[0] == clean_v[-1]:
                clean_v.pop()
            if len(clean_v) < 3:
                continue
            d_f = float(np.dot(n_fin, ordered_pts[0]))
            face_map[(i, j, m)] = {
                "i": i,
                "j": j,
                "m": np.array(m, dtype=int),
                "verts": clean_v,  # list of (vid, (mx,my,mz))
                "n": n_fin,
                "d": d_f,
            }

    v_reps = np.array(v_reps, dtype=float)
    faces = [face_map[k] for k in sorted(face_map.keys())]
    return n, v_reps, L_final_s, faces


class FlatFoamProblem:
    def __init__(self, n, v_reps, L, faces):
        self.n = n
        self.nv = len(v_reps)
        self.nf = len(faces)
        self.faces = faces
        self.x0 = np.concatenate([
            v_reps.ravel(),
            L.ravel(),
            np.concatenate([np.append(f["n"], f["d"]) for f in faces]),
        ])
        self.nvars = len(self.x0)
        self.off_L = 3 * self.nv
        self.off_P = self.off_L + 9
        # Number of constraints: sum(k_f) planarity + nf unit norm + n equal vol + 1 detL
        self.nplan = sum(len(f["verts"]) for f in faces)
        self.ncons = self.nplan + self.nf + self.n + 1
        # Precompute face variable index lists for sparse Hessian
        self.face_local_idx = []
        for f in faces:
            s = set(range(self.off_L, self.off_L + 9))
            for vid, _ in f["verts"]:
                s.update((3 * vid, 3 * vid + 1, 3 * vid + 2))
            self.face_local_idx.append(sorted(s))

    def unpack(self, x):
        V = x[:self.off_L].reshape(self.nv, 3)
        L = x[self.off_L:self.off_P].reshape(3, 3)
        P = x[self.off_P:].reshape(self.nf, 4)
        return V, L, P

    def face_area_and_grad(self, pts):
        k = len(pts)
        c = pts.mean(axis=0)
        rel = pts - c
        rn = np.roll(rel, -1, axis=0)
        avec = 0.5 * np.cross(rel, rn).sum(axis=0)
        area = np.linalg.norm(avec)
        u = avec / area
        # d(avec)/d(p_a) applied to u: 0.5 * (p_{a+1} - p_{a-1}) x u
        p_next = np.roll(pts, -1, axis=0)
        p_prev = np.roll(pts, 1, axis=0)
        grad_pts = 0.5 * np.cross(p_next - p_prev, u)
        return area, grad_pts

    def area_and_grad(self, x):
        V, L, _ = self.unpack(x)
        F = 0.0
        g = np.zeros(self.nvars)
        for f in self.faces:
            m_arr = np.array([m for _, m in f["verts"]], dtype=float)
            vids = [vid for vid, _ in f["verts"]]
            pts = V[vids] + m_arr @ L
            area, gp = self.face_area_and_grad(pts)
            F += area
            for idx, vid in enumerate(vids):
                g[3 * vid:3 * vid + 3] += gp[idx]
            g[self.off_L:self.off_P] += (m_arr.T @ gp).ravel()
        return F, g

    def face_vol_and_grad(self, pts):
        # V = (1/6) * sum_a dot(c, cross(p_a, p_{a+1})) = (1/3) * dot(c, avec)
        k = len(pts)
        c = pts.mean(axis=0)
        pn = np.roll(pts, -1, axis=0)
        pp = np.roll(pts, 1, axis=0)
        cr = np.cross(pts, pn).sum(axis=0)
        vol = np.dot(c, cr) / 6.0
        # dV/dp_a = (1/(6k)) * cr + (1/6) * cross(pn[a] - pp[a], c)
        gp = (cr[None, :] / (6.0 * k)) + np.cross(pn - pp, c) / 6.0
        return vol, gp

    def constraints_and_jac(self, x):
        V, L, P = self.unpack(x)
        c = np.zeros(self.ncons)
        J = np.zeros((self.ncons, self.nvars))
        row = 0
        # 1. Planarity: n_f . p_a - d_f = 0
        for fi, f in enumerate(self.faces):
            nf_vec = P[fi, :3]
            df = P[fi, 3]
            p_off = self.off_P + 4 * fi
            for vid, m in f["verts"]:
                mv = np.array(m, dtype=float)
                pt = V[vid] + mv @ L
                c[row] = np.dot(nf_vec, pt) - df
                J[row, 3 * vid:3 * vid + 3] += nf_vec
                J[row, self.off_L:self.off_P] += np.outer(mv, nf_vec).ravel()
                J[row, p_off:p_off + 3] += pt
                J[row, p_off + 3] -= 1.0
                row += 1
        # 2. Unit normals: |n_f|^2 - 1 = 0
        for fi in range(self.nf):
            nf_vec = P[fi, :3]
            p_off = self.off_P + 4 * fi
            c[row] = np.dot(nf_vec, nf_vec) - 1.0
            J[row, p_off:p_off + 3] = 2.0 * nf_vec
            row += 1
        # 3. Equal volumes: V_i - det(L)/n = 0
        detL = np.linalg.det(L)
        cof = np.linalg.inv(L).T * detL  # d(detL)/dL
        v_row_start = row
        for i in range(self.n):
            c[v_row_start + i] = -detL / self.n
            J[v_row_start + i, self.off_L:self.off_P] = -cof.ravel() / self.n
        for f in self.faces:
            i, j = f["i"], f["j"]
            mf = f["m"].astype(float)
            m_arr = np.array([m for _, m in f["verts"]], dtype=float)
            vids = [vid for vid, _ in f["verts"]]
            pts_i = V[vids] + m_arr @ L
            vi, gpi = self.face_vol_and_grad(pts_i)
            c[v_row_start + i] += vi
            for idx, vid in enumerate(vids):
                J[v_row_start + i, 3 * vid:3 * vid + 3] += gpi[idx]
            J[v_row_start + i, self.off_L:self.off_P] += (m_arr.T @ gpi).ravel()

            m_arr_j = m_arr - mf[None, :]
            pts_j = V[vids] + m_arr_j @ L
            vj, gpj = self.face_vol_and_grad(pts_j)
            c[v_row_start + j] -= vj
            for idx, vid in enumerate(vids):
                J[v_row_start + j, 3 * vid:3 * vid + 3] -= gpj[idx]
            J[v_row_start + j, self.off_L:self.off_P] -= (m_arr_j.T @ gpj).ravel()
        row += self.n
        # 4. det(L) - n = 0
        c[row] = detL - self.n
        J[row, self.off_L:self.off_P] = cof.ravel()
        return c, J

    def hessian_lagrangian(self, x, lam, h=1e-5, include_curv=True):
        # Sparse central-diff Hessian of F and constraint curvature
        W = np.zeros((self.nvars, self.nvars))
        # F Hessian (per face)
        for fi, f in enumerate(self.faces):
            m_arr = np.array([m for _, m in f["verts"]], dtype=float)
            vids = [vid for vid, _ in f["verts"]]
            lidx = self.face_local_idx[fi]

            def f_grad_local(xv):
                V, L, _ = self.unpack(xv)
                pts = V[vids] + m_arr @ L
                _, gp = self.face_area_and_grad(pts)
                out = np.zeros(len(lidx))
                pos = {gi: k for k, gi in enumerate(lidx)}
                for idx, vid in enumerate(vids):
                    for a in range(3):
                        out[pos[3 * vid + a]] += gp[idx, a]
                dL = (m_arr.T @ gp).ravel()
                for a in range(9):
                    out[pos[self.off_L + a]] += dL[a]
                return out

            Hf = np.zeros((len(lidx), len(lidx)))
            xp = x.copy()
            for a, gi in enumerate(lidx):
                base = xp[gi]
                xp[gi] = base + h
                gp = f_grad_local(xp)
                xp[gi] = base - h
                gm = f_grad_local(xp)
                xp[gi] = base
                Hf[:, a] = (gp - gm) / (2.0 * h)
            Hf = 0.5 * (Hf + Hf.T)
            ix = np.ix_(lidx, lidx)
            W[ix] += Hf

        if not include_curv:
            return W

        # Subtract sum lam_k H(c_k)
        # 1. Planarity (analytic bilinear)
        row = 0
        for fi, f in enumerate(self.faces):
            p_off = self.off_P + 4 * fi
            for vid, m in f["verts"]:
                lr = lam[row]
                if lr != 0.0:
                    for a in range(3):
                        W[p_off + a, 3 * vid + a] -= lr
                        W[3 * vid + a, p_off + a] -= lr
                        for b in range(3):
                            if m[b] != 0:
                                W[p_off + a, self.off_L + 3 * b + a] -= lr * m[b]
                                W[self.off_L + 3 * b + a, p_off + a] -= lr * m[b]
                row += 1
        # 2. Unit normals (analytic)
        for fi in range(self.nf):
            lr = lam[row]
            p_off = self.off_P + 4 * fi
            for a in range(3):
                W[p_off + a, p_off + a] -= 2.0 * lr
            row += 1
        # 3. Equal volumes (central diff of analytic gradient per face + detL)
        v_lam = lam[row:row + self.n]
        det_lam = lam[row + self.n]
        for fi, f in enumerate(self.faces):
            li, lj = v_lam[f["i"]], v_lam[f["j"]]
            if li == 0.0 and lj == 0.0:
                continue
            mf = f["m"].astype(float)
            m_arr = np.array([m for _, m in f["verts"]], dtype=float)
            m_arr_j = m_arr - mf[None, :]
            vids = [vid for vid, _ in f["verts"]]
            lidx = self.face_local_idx[fi]
            pos = {gi: k for k, gi in enumerate(lidx)}

            def v_grad_local(xv):
                V, L, _ = self.unpack(xv)
                out = np.zeros(len(lidx))
                if li != 0.0:
                    pts_i = V[vids] + m_arr @ L
                    _, gpi = self.face_vol_and_grad(pts_i)
                    for idx, vid in enumerate(vids):
                        for a in range(3):
                            out[pos[3 * vid + a]] += li * gpi[idx, a]
                    dLi = (m_arr.T @ gpi).ravel()
                    for a in range(9):
                        out[pos[self.off_L + a]] += li * dLi[a]
                if lj != 0.0:
                    pts_j = V[vids] + m_arr_j @ L
                    _, gpj = self.face_vol_and_grad(pts_j)
                    for idx, vid in enumerate(vids):
                        for a in range(3):
                            out[pos[3 * vid + a]] -= lj * gpj[idx, a]
                    dLj = (m_arr_j.T @ gpj).ravel()
                    for a in range(9):
                        out[pos[self.off_L + a]] -= lj * dLj[a]
                return out

            Hv = np.zeros((len(lidx), len(lidx)))
            xp = x.copy()
            for a, gi in enumerate(lidx):
                base = xp[gi]
                xp[gi] = base + h
                gp = v_grad_local(xp)
                xp[gi] = base - h
                gm = v_grad_local(xp)
                xp[gi] = base
                Hv[:, a] = (gp - gm) / (2.0 * h)
            Hv = 0.5 * (Hv + Hv.T)
            ix = np.ix_(lidx, lidx)
            W[ix] -= Hv

        # detL coefficient: det_lam - sum(v_lam)/n
        alpha = det_lam - np.sum(v_lam) / self.n
        if alpha != 0.0:
            Hdet = np.zeros((9, 9))
            xp = x[self.off_L:self.off_P].copy()
            for a in range(9):
                base = xp[a]
                xp[a] = base + h
                Lp = xp.reshape(3, 3)
                gp = (np.linalg.inv(Lp).T * np.linalg.det(Lp)).ravel()
                xp[a] = base - h
                Lm = xp.reshape(3, 3)
                gm = (np.linalg.inv(Lm).T * np.linalg.det(Lm)).ravel()
                xp[a] = base
                Hdet[:, a] = (gp - gm) / (2.0 * h)
            Hdet = 0.5 * (Hdet + Hdet.T)
            W[self.off_L:self.off_P, self.off_L:self.off_P] -= alpha * Hdet
        return W

    def gauge_basis(self, x):
        V, L, P = self.unpack(x)
        B = np.zeros((self.nvars, 6))
        # 3 translations: shift all vertices by e_k, shift d_f by n_f . e_k
        for k in range(3):
            col = B[:, k]
            col[k:self.off_L:3] = 1.0
            for fi in range(self.nf):
                col[self.off_P + 4 * fi + 3] = P[fi, k]
        # 3 infinitesimal rotations: x -> w x x (with w = e_k)
        # Note: row-vector L transforms as L -> L @ R^T, wait v' = v + w x v, so (m @ L)' = m @ L + w x (m @ L)
        for k in range(3):
            w = np.zeros(3)
            w[k] = 1.0
            col = B[:, 3 + k]
            for vid in range(self.nv):
                col[3 * vid:3 * vid + 3] = np.cross(w, V[vid])
            dL = np.cross(w[None, :], L)
            col[self.off_L:self.off_P] = dL.ravel()
            for fi in range(self.nf):
                col[self.off_P + 4 * fi:self.off_P + 4 * fi + 3] = np.cross(w, P[fi, :3])
                # d_f = n_f . p_f is rotationally invariant!
        # Orthonormalize
        Q, _ = np.linalg.qr(B)
        return Q

    def project_to_manifold(self, x_init, rcond=1e-9, max_it=15):
        x = x_init.copy()
        for _ in range(max_it):
            c, J = self.constraints_and_jac(x)
            if np.max(np.abs(c)) < 1e-13:
                return x, True, np.max(np.abs(c))
            dx, *_ = np.linalg.lstsq(J, -c, rcond=rcond)
            x += dx
        c, _ = self.constraints_and_jac(x)
        return x, np.max(np.abs(c)) < 1e-12, float(np.max(np.abs(c)))


def analyze_structure(fname, do_family=False):
    t0 = time.perf_counter()
    with open(os.path.join(DIR_3954, fname), "r", encoding="utf-8") as f:
        data = json.load(f)
    n, v_reps, L, faces = build_periodic_foam(data)
    prob = FlatFoamProblem(n, v_reps, L, faces)
    x = prob.x0
    F0, g0 = prob.area_and_grad(x)
    S = 2.0 * F0 / n
    c0, J0 = prob.constraints_and_jac(x)
    max_c = float(np.max(np.abs(c0)))

    # Quick check of Jacobian vs central FD on 5 random columns
    rng = np.random.default_rng(12345)
    j_cols = rng.choice(prob.nvars, size=5, replace=False)
    j_err = 0.0
    hfd = 1e-6
    for col in j_cols:
        xp, xm = x.copy(), x.copy()
        xp[col] += hfd
        xm[col] -= hfd
        cp, _ = prob.constraints_and_jac(xp)
        cm, _ = prob.constraints_and_jac(xm)
        fd = (cp - cm) / (2 * hfd)
        denom = max(1.0, float(np.linalg.norm(J0[:, col])))
        j_err = max(j_err, float(np.linalg.norm(fd - J0[:, col]) / denom))

    # KKT
    U, sv, Vt = np.linalg.svd(J0, full_matrices=True)
    rank = int(np.sum(sv > sv[0] * 1e-9))
    sv_gap = (float(sv[rank - 1]), float(sv[rank]) if rank < len(sv) else 0.0)
    lam, *_ = np.linalg.lstsq(J0.T, g0, rcond=1e-9)
    kkt_rel = float(np.linalg.norm(g0 - J0.T @ lam) / np.linalg.norm(g0))
    lam_nullity = J0.shape[0] - rank

    # Tangent space minus gauge
    T = Vt[rank:].T  # (nvars, nvars - rank)
    B = prob.gauge_basis(x)
    gauge_in_T = float(np.linalg.norm(J0 @ B) / np.linalg.norm(B))
    # Project T orthogonal to B
    T_orth = T - B @ (B.T @ T)
    u_t, s_t, _ = np.linalg.svd(T_orth, full_matrices=False)
    Z = u_t[:, s_t > 1e-6]
    dof = Z.shape[1]

    # Reduced Hessian
    W = prob.hessian_lagrangian(x, lam, h=1e-5, include_curv=True)
    Hr = Z.T @ W @ Z
    Hr = 0.5 * (Hr + Hr.T)
    eigs = np.linalg.eigvalsh(Hr)
    evals, evecs = np.linalg.eigh(Hr)
    gauge_rayleigh_max = float(np.max(np.abs(np.diag(B.T @ W @ B))))

    # Shifted multiplier
    U_null = U[:, rank:]
    dlam = U_null @ rng.normal(size=U_null.shape[1])
    dlam *= (np.linalg.norm(lam) / max(1e-30, np.linalg.norm(dlam)))
    W_lam2 = prob.hessian_lagrangian(x, lam + dlam, h=1e-5, include_curv=True)
    eigs_lam2 = np.linalg.eigvalsh(0.5 * (Z.T @ W_lam2 @ Z + (Z.T @ W_lam2 @ Z).T))
    eig_shift_lam2 = float(np.max(np.abs(eigs_lam2 - eigs)))

    # Alt step h=3e-5
    W_h2 = prob.hessian_lagrangian(x, lam, h=3e-5, include_curv=True)
    eigs_h2 = np.linalg.eigvalsh(0.5 * (Z.T @ W_h2 @ Z + (Z.T @ W_h2 @ Z).T))
    eig_shift_h = float(np.max(np.abs(eigs_h2 - eigs)))

    # No curvature
    W0 = prob.hessian_lagrangian(x, lam, h=1e-5, include_curv=False)
    eigs_nocurv = np.linalg.eigvalsh(0.5 * (Z.T @ W0 @ Z + (Z.T @ W0 @ Z).T))
    n_neg_nocurv = int(np.sum(eigs_nocurv < -1e-7))

    # Feasible curves: softest mode + 2 random tangent directions
    curves_info = []
    if "nostretch" not in data.get("opts", []):
        dirs = [Z @ evecs[:, 0]]
        for _ in range(2):
            v = Z @ rng.normal(size=dof)
            dirs.append(v / np.linalg.norm(v))
        for d in dirs:
            mu = float(d @ W @ d)
            ratios = []
            for t in (2e-3, 1e-3):
                xp, ok, _ = prob.project_to_manifold(x + t * d, rcond=1e-9)
                Fp, _ = prob.area_and_grad(xp)
                dF = Fp - F0
                ratios.append(float(dF / (0.5 * mu * t * t)) if ok else float("nan"))
            curves_info.append((mu, ratios))
    else:
        # Negative control: projected negative gradient
        pg = T @ (T.T @ (-g0))
        pg /= np.linalg.norm(pg)
        for t in (1e-3, 1e-4):
            xp, ok, _ = prob.project_to_manifold(x + t * pg, rcond=1e-9)
            Fp, _ = prob.area_and_grad(xp)
            Sp = 2.0 * Fp / n
            pred = t * float(np.dot(g0, pg)) * 2.0 / n
            curves_info.append((t, ok, Sp - S, pred))

    dt = time.perf_counter() - t0
    print(f"\n[{fname}] n={n} faces={prob.nf} verts={prob.nv} vars={prob.nvars} cons={prob.ncons} ({dt:.2f}s)")
    print(f"  S={S:.15f} (json={data['S']:.15f}, diff={S - data['S']:+.2e}), max_c={max_c:.2e}, j_err={j_err:.2e}")
    print(f"  rank={rank}, sv_gap=[{sv_gap[0]:.4f}, {sv_gap[1]:.2e}], tangent={T.shape[1]}, dof={dof}, kkt_rel={kkt_rel:.2e}")
    print(f"  gauge_in_T={gauge_in_T:.2e}, gauge_rayleigh_max={gauge_rayleigh_max:.2e}")
    print(f"  eig_min={eigs[0]:.6f}, 2nd={eigs[1]:.6f}, max={eigs[-1]:.6f}, n_neg={int(np.sum(eigs < -1e-7))}")
    print(f"  lam_nullity={lam_nullity}, eig_shift_lam2={eig_shift_lam2:.2e}, eig_shift_h={eig_shift_h:.2e}")
    print(f"  no_curv: n_neg={n_neg_nocurv}, eig_min={eigs_nocurv[0]:.6f}")
    if "nostretch" not in data.get("opts", []):
        print(f"  curves (mu, [t=2e-3, 1e-3]): {[(round(m, 5), [round(r, 5) for r in rs]) for m, rs in curves_info]}")
    else:
        print(f"  nostretch -grad move: {[(t, ok, f'{dS:.3e}', f'{pred:.3e}') for t, ok, dS, pred in curves_info]}")

    if do_family:
        analyze_family(data, prob, n, L)


def analyze_family(data, prob, n, L_norm):
    L_ref0 = np.array(data["lattice_ref"], dtype=float)
    G0 = np.array(data["G"], dtype=float)
    frac0 = np.array(data["frac_sites"], dtype=float) % 1.0
    w0 = np.array(data["weights"], dtype=float)
    if np.linalg.det(L_ref0) < 0:
        L_ref0 = -L_ref0
    if np.linalg.det(L_ref0 @ G0) < 0:
        G0 = -G0
    scale = (n / np.linalg.det(L_ref0 @ G0)) ** (1.0 / 3.0)
    L_ref0 = L_ref0 * scale
    w0 = w0 * (scale ** 2)

    # Map parameter vector -> flat foam state x (with fixed combinatorics from prob.faces!)
    # Each face f=(i,j,m) defines a plane from power diagram bisector transformed by G
    # Each vertex in a simple foam is intersection of 4 cells (or 3 distinct face planes)
    # Build vertex -> 3 incident faces (with shift!)
    face_lookup = {}
    for fi, f in enumerate(prob.faces):
        face_lookup[fi] = f
    v_planes = [[] for _ in range(prob.nv)]
    for fi, f in enumerate(prob.faces):
        for vid, mv in f["verts"]:
            v_planes[vid].append((fi, np.array(mv, dtype=float)))

    def eval_map(L_ref, G, frac, w):
        sites_ref = frac @ L_ref
        L_fin = L_ref @ G
        # Compute plane (n_f, d_f) in final coords for each face
        # Since x_fin = x_ref @ G => x_ref = x_fin @ inv(G), so a_ref . x_ref = (inv(G) @ a_ref) . x_fin
        Ginv = np.linalg.inv(G)
        planes = np.zeros((prob.nf, 4))
        for fi, f in enumerate(prob.faces):
            i, j, mf = f["i"], f["j"], f["m"].astype(float)
            si = sites_ref[i]
            pj = sites_ref[j] + mf @ L_ref
            a_ref = 2.0 * (pj - si)
            b_ref = np.dot(pj, pj) - np.dot(si, si) - w[j] + w[i]
            a_fin = Ginv @ a_ref
            nrm = np.linalg.norm(a_fin)
            planes[fi, :3] = a_fin / nrm
            planes[fi, 3] = b_ref / nrm
        # Intersect 3 best-conditioned incident planes for each vertex rep
        V = np.zeros((prob.nv, 3))
        for vid in range(prob.nv):
            best_det = -1.0
            best_M = None
            best_rhs = None
            cands = v_planes[vid]
            for a in range(len(cands)):
                fa, ma = cands[a]
                na, da = planes[fa, :3], planes[fa, 3] - np.dot(planes[fa, :3], ma @ L_fin)
                for b in range(a + 1, len(cands)):
                    fb, mb = cands[b]
                    nb, db = planes[fb, :3], planes[fb, 3] - np.dot(planes[fb, :3], mb @ L_fin)
                    for c_idx in range(b + 1, len(cands)):
                        fc, mc = cands[c_idx]
                        nc, dc = planes[fc, :3], planes[fc, 3] - np.dot(planes[fc, :3], mc @ L_fin)
                        M = np.vstack([na, nb, nc])
                        det = abs(np.linalg.det(M))
                        if det > best_det:
                            best_det = det
                            best_M = M
                            best_rhs = np.array([da, db, dc])
            V[vid] = np.linalg.solve(best_M, best_rhs)
        return np.concatenate([V.ravel(), L_fin.ravel(), planes.ravel()])

    x_repro = eval_map(L_ref0, G0, frac0, w0)
    repro_err = float(np.max(np.abs(x_repro - prob.x0)))
    # Align plane sign if needed
    for fi in range(prob.nf):
        off = prob.off_P + 4 * fi
        if np.dot(x_repro[off:off + 3], prob.x0[off:off + 3]) < 0:
            x_repro[off:off + 4] *= -1
    repro_err = float(np.max(np.abs(x_repro - prob.x0)))

    # Flat tangent spaces: noVol (planarity + unit_norm + detL) and eqVol (all)
    c0, J0 = prob.constraints_and_jac(prob.x0)
    n_nv = prob.nplan + prob.nf
    J_noVol = np.vstack([J0[:n_nv], J0[-1:]])
    _, sv_nv, Vt_nv = np.linalg.svd(J_noVol, full_matrices=True)
    rk_nv = int(np.sum(sv_nv > sv_nv[0] * 1e-9))
    B = prob.gauge_basis(prob.x0)
    # Dimension of flat_noVol mod gauge
    T_nv = Vt_nv[rk_nv:].T
    flat_noVol_dim = T_nv.shape[1] - 6

    _, sv_eq, Vt_eq = np.linalg.svd(J0, full_matrices=True)
    rk_eq = int(np.sum(sv_eq > sv_eq[0] * 1e-9))
    flat_eqVol_dim = (prob.nvars - rk_eq) - 6

    for fixG in (False, True):
        # Pack params: L_ref(9), (optional G(9)), frac(3n), w(n)
        p0_list = [L_ref0.ravel()]
        if not fixG:
            p0_list.append(G0.ravel())
        p0_list.extend([frac0.ravel(), w0.ravel()])
        p0 = np.concatenate(p0_list)

        def f_vec(p):
            idx = 0
            Lr = p[idx:idx + 9].reshape(3, 3); idx += 9
            if not fixG:
                G = p[idx:idx + 9].reshape(3, 3); idx += 9
            else:
                G = G0
            fr = p[idx:idx + 3 * n].reshape(n, 3); idx += 3 * n
            wv = p[idx:idx + n]
            return eval_map(Lr, G, fr, wv)

        eps = 1e-6
        D = np.zeros((prob.nvars, len(p0)))
        for k in range(len(p0)):
            pp, pm = p0.copy(), p0.copy()
            pp[k] += eps
            pm[k] -= eps
            D[:, k] = (f_vec(pp) - f_vec(pm)) / (2 * eps)
        # Filter to detL = n tangent (J_det @ D @ u = 0)
        J_det = J0[-1:, :] @ D
        _, s_d, Vt_d = np.linalg.svd(J_det, full_matrices=True)
        rk_d = int(np.sum(s_d > s_d[0] * 1e-9))
        D_det = D @ Vt_d[rk_d:].T
        # Combine with gauge? Check rank of [D_det, B] - 6
        sv_f = np.linalg.svd(np.hstack([D_det, B]), compute_uv=False)
        # Subtract 6 for gauge
        rk_f = int(np.sum(sv_f > sv_f[0] * 1e-8))
        fam_noVol = rk_f - 6

        # Equal vol tangent: J_vol @ D_det @ u = 0
        J_vol_all = J0[n_nv:-1, :] @ D_det
        _, s_v, Vt_v = np.linalg.svd(J_vol_all, full_matrices=True)
        rk_v = int(np.sum(s_v > s_v[0] * 1e-9))
        D_eq = D_det @ Vt_v[rk_v:].T
        sv_fe = np.linalg.svd(np.hstack([D_eq, B]), compute_uv=False)
        rk_fe = int(np.sum(sv_fe > sv_fe[0] * 1e-8))
        fam_eqVol = rk_fe - 6
        sv_gap_f = (float(sv_f[rk_f - 1]), float(sv_f[rk_f]) if rk_f < len(sv_f) else 0.0)
        plan_err = float(np.max(np.abs(J0[:n_nv] @ D_det)))
        print(f"  family(fixG={fixG}): repro={repro_err:.2e}, plan_err={plan_err:.2e}, "
              f"noVol={fam_noVol}/{flat_noVol_dim}, eqVol={fam_eqVol}/{flat_eqVol_dim}, "
              f"sv_gap=[{sv_gap_f[0]:.4e}, {sv_gap_f[1]:.2e}]")


def main():
    t_start = time.perf_counter()
    audit_af90_tables()
    test_toy_control()
    analyze_structure("kelvin-free.json", do_family=True)
    analyze_structure("n20_Phys27-free.json", do_family=True)
    analyze_structure("n20_Phys18-free.json", do_family=True)
    analyze_structure("n20_Phys18-nostretch.json", do_family=False)
    # Fast first-order rank/dof check on N02 (confirms md table typo 70 vs 64)
    with open(os.path.join(DIR_3954, "n20_N02-free.json"), "r", encoding="utf-8") as f:
        d_n02 = json.load(f)
    n02, v02, L02, f02 = build_periodic_foam(d_n02)
    p02 = FlatFoamProblem(n02, v02, L02, f02)
    F02, g02 = p02.area_and_grad(p02.x0)
    c02, J02 = p02.constraints_and_jac(p02.x0)
    sv02 = np.linalg.svd(J02, compute_uv=False)
    rk02 = int(np.sum(sv02 > sv02[0] * 1e-9))
    lam02, *_ = np.linalg.lstsq(J02.T, g02, rcond=1e-9)
    kkt02 = float(np.linalg.norm(g02 - J02.T @ lam02) / np.linalg.norm(g02))
    print(f"\n[n20_N02-free.json first-order check] n={n02} faces={p02.nf} verts={p02.nv} vars={p02.nvars} cons={p02.ncons} "
          f"S={2*F02/n02:.15f} max_c={np.max(np.abs(c02)):.2e} kkt_rel={kkt02:.2e} "
          f"rank={rk02} tangent={p02.nvars - rk02} dof_mod_gauge={p02.nvars - rk02 - 6}")
    print(f"\nTotal runtime: {time.perf_counter() - t_start:.2f}s")


if __name__ == "__main__":
    main()
