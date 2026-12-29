#!/usr/bin/env python3
"""Independent primary-source verification of pool/legacy-9f5b1de5bf0b
(Pynaert et al., 2025, WES 10, 2663-2684; pyfsi/AWEsim@0a0b4baa).

Strictly passive read-only inspection of fetched Crossref metadata,
Copernicus JATS XML, pinned GitHub source/journal files, and archived CSV.
Never compiles or executes any author code.
"""
import csv, hashlib, io, json, math, re, sys, time
from fractions import Fraction
import numpy as np
import requests

COMMIT = "0a0b4baa6fdb83ac109448d37f44a44d80a67887"
RAW = f"https://raw.githubusercontent.com/pyfsi/AWEsim/{COMMIT}"


def get_bytes(url, timeout=30):
    for attempt in range(4):
        r = requests.get(url, timeout=timeout)
        if r.status_code != 503:
            return r.status_code, r.content
        time.sleep(1.5 * (attempt + 1))
    return r.status_code, r.content


def sha16(b):
    return hashlib.sha256(b).hexdigest()[:16]


def main():
    t0 = time.time()
    # 1. Crossref
    st, cb = get_bytes("https://api.crossref.org/works/10.5194/wes-10-2663-2025")
    if st == 200:
        msg = json.loads(cb)["message"]
        print(f"CROSSREF: status=200 update-to={msg.get('update-to')} updated-by={msg.get('updated-by')} pages={msg.get('page')}")
    else:
        print(f"CROSSREF: status={st}")

    # 2. Copernicus JATS XML
    st_x, xml_b = get_bytes("https://wes.copernicus.org/articles/10/2663/2025/wes-10-2663-2025.xml")
    print(f"XML: status={st_x} bytes={len(xml_b)} sha256={sha16(xml_b)}")
    if st_x == 200:
        xt = xml_b.decode("utf-8", errors="replace")

        def clean(s):
            return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()

        for lbl, pat in (
            ("Eq28", r'id="Ch1\.E28".*?</disp-formula>'),
            ("Eq29", r'id="Ch1\.E29".*?</disp-formula>'),
            ("Eq30", r'id="Ch1\.E30".*?</disp-formula>'),
            ("Eq11_tail", r'id="Ch1\.E11".*?</disp-formula>'),
            ("Eq12", r'id="Ch1\.E12".*?</disp-formula>'),
            ("EqA3", r'<label>A3</label>.*?</disp-formula>'),
            ("TableB1_J", r'<label>B1</label>.*?</table>'),
            ("Sect6.2_rudder", r'constraint for trajectory generation is.{0,120}'),
            ("Table1_times", r'<label>1</label>.*?</table>'),
            ("Sect3.3_ustar", r'0\.3829.{0,120}'),
            ("Sect3.3_z0", r'0\.0002.{0,120}'),
        ):
            m = re.search(pat, xt, flags=re.S)
            if not m:
                print(f"  XML[{lbl}]: NOT FOUND")
            else:
                txt = clean(m.group(0))
                if lbl == "Eq11_tail":
                    txt = txt[-200:]
                elif lbl == "Table1_times":
                    txt = txt[:320]
                print(f"  XML[{lbl}]: {txt[:260]}")

    # 3. Pinned repo files + upstream awebox
    files = {
        "f_aero_sim0": f"{RAW}/cases/case_megawes_1loop_12mps/SIM0/AWEbox/f_aero_CFDFW.py",
        "f_aero_fn": f"{RAW}/functions/simulation/awebox/f_aero_CFDFW.py",
        "ext_forces": f"{RAW}/cases/case_megawes_1loop_12mps/SIM0/AWEbox/megawes_external_forces_simulation.py",
        "rbm_fluent": f"{RAW}/cases/case_megawes_1loop_12mps/SIM0/AWEbox/rigid_body_motion_fluent.py",
        "abl_c": f"{RAW}/cases/case_megawes_1loop_12mps/PRE/CFD/setup/ABL_koSST.c",
        "set_jou": f"{RAW}/cases/case_megawes_1loop_12mps/PRE/CFD/setup/set_simulation.jou",
        "patches_jou": f"{RAW}/cases/case_megawes_1loop_12mps/PRE/CFD/setup/patches.jou",
        "aero_sd": f"{RAW}/functions/aerodynamics/aero_from_SD.py",
        "compute": f"{RAW}/functions/postprocessing/compute.py",
        "megawes_upstream": "https://raw.githubusercontent.com/awebox/awebox/master/awebox/opts/kite_data/megawes_data.py",
    }
    texts = {}
    print("\nREPO_FILES:")
    for k, url in files.items():
        st_f, b = get_bytes(url)
        print(f"  {k:17s}: status={st_f} bytes={len(b):6d} sha256={sha16(b)}")
        if st_f == 200:
            texts[k] = b.decode("utf-8", errors="replace")

    def show_lines(key, idxs):
        if key not in texts:
            print(f"  [{key}]: UNAVAILABLE")
            return
        ls = texts[key].splitlines()
        print(f"  [{key}]")
        for i in idxs:
            if 1 <= i <= len(ls):
                print(f"    L{i}: {ls[i-1]}")

    show_lines("f_aero_sim0", [34, 49, 50, 75, 117, 120, 152, 155])
    show_lines("ext_forces", [260, 261, 262, 263, 303])
    show_lines("abl_c", [5, 7, 8, 52, 70])
    show_lines("set_jou", [174, 176, 212, 276])
    show_lines("aero_sd", [111, 124, 170, 247, 248])
    show_lines("compute", [154, 160, 256, 311])
    show_lines("rbm_fluent", [10, 27])
    show_lines("megawes_upstream", [59, 60, 61])

    # Verify id=8 is 'air' in set_simulation.jou
    if "set_jou" in texts:
        sj = texts["set_jou"].splitlines()
        air_hits = [(i, l) for i, l in enumerate(sj, 1) if "id=8)" in l]
        print("  [set_jou id=8)]:", air_hits[:4])

    # 4. Archived CSV checks
    st_csv, csv_b = get_bytes(f"{RAW}/cases/case_megawes_1loop_12mps/SIM0/AWEbox/Flight_path/megawes_optimised_path_cfd.csv")
    print(f"\nCSV: status={st_csv} bytes={len(csv_b)} sha256={sha16(csv_b)}")
    if st_csv == 200:
        rows = list(csv.DictReader(io.StringIO(csv_b.decode("utf-8", errors="replace"))))
        cols = list(rows[0].keys())
        tcol = next((c for c in cols if "time" in c.lower() or c == "t_0" or c == "t"), cols[0])
        dcol = next((c for c in cols if "dens" in c.lower() or "rho" in c.lower()), None)
        print(f"  rows={len(rows)} cols={len(cols)} tcol={tcol} dcol={dcol}")
        ts = [float(r[tcol]) for r in rows]
        lams = [float(r["z_lambda10_0"]) for r in rows]
        pcurs = [float(r["outputs_performance_p_current_0"]) for r in rows]
        drs = [math.degrees(float(r["x_delta10_2"])) for r in rows]
        rhos = [float(r[dcol]) for r in rows] if dcol else []
        print(f"  T={ts[-1]:.4f} s, lam=[{min(lams):.3f},{max(lams):.3f}] N/m, p_mean={sum(pcurs)/len(pcurs)/1e3:.2f} kW, p_min={min(pcurs)/1e6:.3f} MW, p_max={max(pcurs)/1e6:.3f} MW")
        print(f"  rudder=[{min(drs):.4f},{max(drs):.4f}] deg" + (f", ISA rho=[{min(rhos):.6f},{max(rhos):.6f}] kg/m^3" if rhos else ""))
        if rhos:
            print(f"  Fluent 1.225 bias vs ISA: min={(1.225/max(rhos)-1)*100:+.2f}%, max={(1.225/min(rhos)-1)*100:+.2f}%, mean={(1.225/(sum(rhos)/len(rhos))-1)*100:+.2f}%")

        # Eq. (12) sign check across all 600 rows
        max_pos = max_neg = 0.0
        for r in rows:
            lam = float(r["z_lambda10_0"])
            lt = float(r["x_l_t_0"])
            dlt = float(r["x_dl_t_0"])
            pc = float(r["outputs_performance_p_current_0"])
            max_pos = max(max_pos, abs(pc - lam * lt * dlt))
            max_neg = max(max_neg, abs(pc + lam * lt * dlt))
        print(f"  Eq12_CSV: max|p - (+lam*l*dl)|={max_pos/1e3:.2f} kW, max|p - (-lam*l*dl)|={max_neg/1e6:.3f} MW")

        # F1 startup blending check
        fcols = sorted(c for c in cols if "f_aero" in c.lower())
        if len(fcols) >= 3:
            for ri, n in ((32, 221), (48, 330)):
                r = rows[ri]
                fx, fy, fz = [float(r[c]) for c in fcols[:3]]
                fn = math.sqrt(fx * fx + fy * fy + fz * fz)
                w = Fraction(n - 220, 220)
                ws = float(2 * w - 1)
                print(f"  F1 Row {ri} (t={float(r[tcol]):.4f}s, n={n}): fcols={fcols[:3]} ||f_a||={fn/1e3:.2f} kN, (2w-1)={ws:+.5f}, err={abs(ws-1)*fn/1e3:.2f} kN ({abs(ws-1)*100:.2f}%)")
        else:
            print("  F1 fcols:", fcols[:10], [c for c in cols if "aero" in c.lower()][:10])

        # F4 kinematics + 600-row 5ms error
        def read_r10(r):
            v = [float(r[f"x_r10_{i}"]) for i in range(9)]
            return np.array([[v[3 * i + j] for j in range(3)] for i in range(3)])

        def skew(w):
            return np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]], float)

        def rod(w, dt):
            wn = np.linalg.norm(w)
            th = wn * dt
            if th == 0:
                return np.eye(3)
            K = skew(w / wn)
            return np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * (K @ K)

        def proj(M):
            U, _, Vt = np.linalg.svd(M)
            return U @ Vt

        def ang(A, B):
            return math.degrees(math.acos(np.clip((np.trace(A.T @ B) - 1) / 2, -1, 1)))

        r100, r101 = read_r10(rows[100]), read_r10(rows[101])
        om100 = np.array([float(rows[100][f"x_omega10_{i}"]) for i in range(3)])
        dt100 = float(rows[101][tcol]) - float(rows[100][tcol])
        rd = (r101 - r100) / dt100
        print(f"  F4_KINEMATICS Row 100-101 (dt={dt100:.5f}s): ||rdot-(-Om*r10)||_F={np.linalg.norm(rd+skew(om100)@r100):.3e}, ||rdot-(+r10*Om)||_F={np.linalg.norm(rd-r100@skew(om100)):.3f}")

        max_ab = max_af = 0.0
        mr = -1
        ons = []
        for idx, r in enumerate(rows):
            r10 = proj(read_r10(r))
            om = np.array([float(r[f"x_omega10_{i}"]) for i in range(3)])
            ons.append(float(np.linalg.norm(om)))
            R = r10.T
            r10_ex = (R @ rod(om, 0.005)).T
            r10_b = proj(r10 + r10 @ skew(om) * 0.005)
            r10_f = proj(R + R @ skew(om) * 0.005).T
            ab = ang(r10_ex, r10_b)
            af = ang(r10_ex, r10_f)
            if ab > max_ab:
                max_ab = ab; mr = idx
            if af > max_af:
                max_af = af
        rms = math.sqrt(sum(x * x for x in ons) / len(ons))
        print(f"  F4_CSV_600: max_bug_5ms={max_ab:.5f} deg (Row {mr}), max_fix_5ms={max_af:.3e} deg, om_rms={rms:.4f} rad/s, det_4000={(1+rms**2*0.005**2)**4000:.6f}")

        # 1s iterated at Row 91
        r10_cur = proj(read_r10(rows[91]))
        om91 = np.array([float(rows[91][f"x_omega10_{i}"]) for i in range(3)])
        R_cur = r10_cur.T
        step_ex = rod(om91, 0.005)
        for _ in range(200):
            R_cur = R_cur @ step_ex
            r10_cur = proj(r10_cur + r10_cur @ skew(om91) * 0.005)
        print(f"  F4_1s_Row91: cum_err={ang(R_cur.T, r10_cur):.2f} deg")

    # 5. Algebraic checks for F2, F5, F6a, F7, Table 1
    cxq = (-0.4645, 8.5417, -10.8181)
    czq = (-5.6405, 60.9970, 240.6406)
    poly = lambda c, a: c[0] + c[1] * a + c[2] * a * a
    print("\nALGEBRAIC_CHECKS:")
    print(f"  F2 alpha=0: czq/cxq={poly(czq,0)/poly(cxq,0):.3f}x; alpha=4deg: czq={poly(czq,math.radians(4)):+.4f} cxq={poly(cxq,math.radians(4)):+.4f}")
    dcz40 = (poly(cxq, 0) - poly(czq, 0)) * ((150.45 / 42.47) * math.radians(40) / 120.0)
    print(f"  F2 q=40 deg/s (Va=60, rho=1.225): dCz={dcz40:+.5f}, |dFz|={abs(dcz40)*0.5*1.225*3600*150.45/1e3:.2f} kN")
    a, th = math.radians(5), math.radians(40)
    qx, qz = -80 * math.cos(a) * math.cos(th), -80 * (math.sin(a) - math.sin(th))
    v_a3 = math.hypot(qx, qz)
    vbx, vbz = math.cos(th) * qx - math.sin(th) * qz, math.sin(th) * qx + math.cos(th) * qz
    print(f"  F5 EqA3 (alpha=5, theta=40, Va=80): |qdot|={v_a3:.3f} m/s ({(v_a3/80-1)*100:+.2f}%), d_alpha={math.degrees(math.atan2(-vbz,-vbx))-5:+.3f} deg")
    J = np.array([[5.768e5, 0.0, 0.0], [0.0, 8.107e4, 0.0], [0.47, 0.0, 6.5002e5]])
    w0 = np.array([0.2, 0.5, 0.4])
    Jw = J @ w0
    wd = np.linalg.solve(J, -np.cross(w0, Jw))
    print(f"  F6a J_asym dT/dt={0.5*(wd@Jw + w0@(J@wd)):+.6e} W")
    print(f"  F6b Table1 Fluent+Coupling+Save={round(130.4+2.9+41.3,1)} h (==Total 174.6), +MPC={round(130.4+2.9+41.3+0.7,1)} h")
    z0, C1, C2 = 0.0002, -0.04, 0.53
    z_crit = z0 * (math.exp(-C2 / C1) - 1.0)
    u_star_fl = 0.4187 * 12.0 / math.log(100.0 / z0)
    k_eq = (u_star_fl ** 2) / math.sqrt(0.09)
    ks_bl = 9.793 * z0 / 0.5
    vw100_pap = (0.3829 / 0.42) * math.log((100.0 + z0) / z0)
    print(f"  F7 z_crit={z_crit:.4f} m ({(600-z_crit)/6:.2f}% NaN), k_eq={k_eq:.4f} (k=1 is {1/k_eq:.3f}x), ks_blocken={ks_bl:.6f} (0.5m is {0.5/ks_bl:.2f}x), vw100(pap)={vw100_pap:.3f} m/s")
    print(f"TOTAL_TIME: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8")
    main()
