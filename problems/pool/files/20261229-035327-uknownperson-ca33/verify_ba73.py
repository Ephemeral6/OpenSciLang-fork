#!/usr/bin/env python3
"""Independent primary-source verification of pool/legacy-ba7383bcc6be
(Sigl et al., 2022, ESSD 14, 3167-3195; PANGAEA HolVol v1.0 VSSI NetCDF).

Read-only fetch and verification. Never executes author code.
"""
import hashlib, io, json, math, re, sys, time
from fractions import Fraction
from pathlib import Path
import h5py
import numpy as np
import requests
from scipy import stats


def sha16(b):
    return hashlib.sha256(b).hexdigest()[:16]


def main():
    t0 = time.time()
    # 1. Crossref
    r_cr = requests.get("https://api.crossref.org/works/10.5194/essd-14-3167-2022", timeout=30)
    if r_cr.status_code == 200:
        msg = r_cr.json()["message"]
        print(f"CROSSREF: status=200 update-to={msg.get('update-to')} updated-by={msg.get('updated-by')} pages={msg.get('page')}")
    else:
        print(f"CROSSREF: status={r_cr.status_code}")

    # 2. Copernicus JATS XML
    r_xml = requests.get("https://essd.copernicus.org/articles/14/3167/2022/essd-14-3167-2022.xml", timeout=30)
    print(f"XML: status={r_xml.status_code} bytes={len(r_xml.content)} sha256={sha16(r_xml.content)}")
    if r_xml.status_code == 200:
        xt = r_xml.content.decode("utf-8", errors="replace")

        def clean(s):
            return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()

        def grab(lbl, pat, ctx=120):
            m = re.search(pat, xt, flags=re.S | re.I)
            if not m:
                print(f"  XML[{lbl}]: NOT FOUND")
                return
            s = clean(xt[max(0, m.start() - 40):min(len(xt), m.end() + ctx)])
            print(f"  XML[{lbl}]: {s[:260]}")

        grab("CE1_S26_43pct", r"overestimated by.{0,30}43", 60)
        grab("CE1_S311_43pct", r"at least.{0,20}43.{0,40}factor of 10", 40)
        grab("CE2_abs_counts", r"329.{0,120}426.{0,120}88", 60)
        grab("CE2_abs_7410", r"7410", 80)
        grab("CE2_S31_shares", r"75\s*%.{0,180}18\s*%.{0,120}4\s*%", 60)
        grab("CE3_76_41", r"76.{0,80}century.{0,120}41\s*%", 40)
        grab("CE3_8of10", r"8 of the 10 largest.{0,120}", 60)
        grab("CE3_plus22", r"6700.{0,60}4300.{0,120}22\s*%", 60)
        grab("CE5_379yr", r"379.{0,40}years", 60)
        grab("CE6_p001", r"N.{0,10}98.{0,240}p.{0,15}0\.01", 80)
        grab("CE8_16_86", r"16\s*%.{0,120}86\s*%", 60)
        # Table 3 rows 3 & 8
        grab("CE5_T3_r3", r"9714.{0,100}9678.{0,60}37", 40)
        grab("CE5_T3_r8", r"9853.{0,100}9833.{0,60}21", 40)

    # 3. PANGAEA HolVol v1.0 VSSI NetCDF (112 KB)
    nc_url = "https://download.pangaea.de/dataset/928646/files/HolVol_volcanic_stratospheric_sulfur_injection_v1.0.nc"
    nc_path = Path(__file__).resolve().parent / "holvol_v1.nc"
    if not nc_path.exists():
        r_nc = requests.get(nc_url, timeout=30)
        print(f"\nPANGAEA_NC: status={r_nc.status_code} bytes={len(r_nc.content)} sha256={sha16(r_nc.content)}")
        if r_nc.status_code == 200:
            nc_path.write_bytes(r_nc.content)
    else:
        b = nc_path.read_bytes()
        print(f"\nPANGAEA_NC (cached): bytes={len(b)} sha256={sha16(b)}")

    if nc_path.exists():
        with h5py.File(nc_path, "r") as f:
            keys = list(f.keys())
            print("  NC keys:", keys)
            print("  NC attrs:", {k: str(v) for k, v in f.attrs.items()})
            yr = np.array(f["year"][:], dtype=float)
            lat = np.array(f["lat"][:], dtype=float)
            vssi = np.array(f["vssi"][:], dtype=float)
            sig = np.array(f["sigma_vssi"][:], dtype=float)
            hemi = np.array(f["hemi"][:], dtype=float)
            dur = np.array(f["duration"][:], dtype=float)
            print(f"  N={len(yr)}, yr=[{yr.min():.0f}, {yr.max():.0f}], sum_vssi={vssi.sum():.2f}, sum_dur={dur.sum():.0f} mo ({dur.sum()/12:.1f} yr)")
            raw_gt1 = vssi > 1.0
            print(f"  raw >1.0: N={raw_gt1.sum()}, sum_vssi={vssi[raw_gt1].sum():.2f}")
            print(f"  raw >1.0 by region: trop={((lat==5)|(lat==-8)|(np.abs(lat)<30))[raw_gt1].sum()}, SHET={(lat<=-30)[raw_gt1].sum()} (sum={vssi[raw_gt1 & (lat<=-30)].sum():.2f})")
            print(f"  post-1900 rows: {(yr > 1900).sum()}")

            # CE4 row-level checks (0-based vs 1-based: check both by matching year/vssi)
            u_G = math.hypot(0.33, 0.16)
            u_A = math.hypot(0.20, 0.09)
            u_prol = math.hypot(4.70, u_G)
            def sig_bip(v, h, lg=1.0, la=1.0):
                wg = (lg * h) / (lg * h + la)
                wa = la / (lg * h + la)
                return v * math.hypot(u_G * wg, u_A * wa)

            # Find specific rows
            print("  CE4 checks:")
            for label, mask in [
                ("idx506 (-2575, lat=-37)", (np.round(yr) == -2575) & (np.round(lat) == -37)),
                ("536 CE (lat=48)", (np.round(yr) == 536) & (np.round(lat) == 48)),
                ("Crater Lake (-5624, v>100)", (yr >= -5626) & (yr <= -5622) & (vssi > 100)),
                ("Aniakchak (-1629, lat=60)", (np.round(yr) == -1629) & (vssi > 15)),
                ("1512 CE (lat=64)", (np.round(yr) == 1512)),
                ("782 CE (lat=-37)", (np.round(yr) == 782) & (np.round(lat) == -37)),
                ("-3097 (lat=64)", (np.round(yr) == -3097) & (np.round(lat) == 64)),
                ("Samalas (1258)", (np.round(yr) == 1258) & (vssi > 50)),
                ("Krakatau (1884)", (np.round(yr) == 1884)),
                ("Changbaishan 940-952", (yr >= 940) & (yr <= 952)),
                ("Okmok -48..-43", (yr >= -48) & (yr <= -43) & (vssi > 20)),
            ]:
                idxs = np.where(mask)[0]
                if len(idxs) == 0:
                    print(f"    {label}: 0 rows")
                for i in idxs:
                    extra = ""
                    if hemi[i] > 0:
                        extra = f" | bip_eq={sig_bip(vssi[i], hemi[i], 1, 1):.2f} bip_057={sig_bip(vssi[i], hemi[i], 0.57, 1):.2f}"
                    print(f"    {label} [i={i}]: yr={yr[i]:.0f} lat={lat[i]:.1f} vssi={vssi[i]:.2f} sig={sig[i]:.2f} hemi={hemi[i]:.2f} dur={dur[i]:.0f} sig/v={sig[i]/vssi[i]:.4f}{extra}")

            # 3 unipolar lat=+5 rows
            unip_t5 = np.where((lat == 5.0) & (hemi < 0))[0]
            print(f"  Unipolar lat=+5 (hemi<0): count={len(unip_t5)}")
            for i in unip_t5:
                print(f"    i={i}: yr={yr[i]:.0f} vssi={vssi[i]:.2f} sig={sig[i]:.2f} sig/v={sig[i]/vssi[i]:.4f}")

            # Reverse-engineered sigma model exact match count across all 1384 rows
            # prolonged: dur>0; bipolar: hemi>0; unipolar: hemi<=0
            ok_cnt = 0
            for i in range(len(yr)):
                v, s_, h, d_, l_ = vssi[i], sig[i], hemi[i], dur[i], lat[i]
                if v <= 0:
                    continue
                if d_ > 0:
                    pred = v * u_prol
                elif h > 0:
                    pred = sig_bip(v, h, 1.0, 1.0)
                    if abs(s_ - pred) > 0.05 and l_ >= 30:
                        pred = sig_bip(v, h, 0.57, 1.0)
                else:
                    pred = v * (u_G if l_ >= 30 else u_A)
                if abs(s_ - pred) <= 0.05:
                    ok_cnt += 1
            print(f"  Sigma formula matches (tol 0.05 Tg S): {ok_cnt}/{len(yr)}")

            # Top 10 VSSI rows
            order = np.argsort(-vssi)[:10]
            print("  Top 10 raw rows:")
            in_mid = 0
            in_early = 0
            for rank, i in enumerate(order, 1):
                if -6700 <= yr[i] <= -4300:
                    in_mid += 1
                if -9500 <= yr[i] <= -7000:
                    in_early += 1
                print(f"    #{rank:2d} i={i:4d}: yr={yr[i]:6.0f} lat={lat[i]:5.1f} vssi={vssi[i]:6.2f}")
            print(f"  Top 10 in 6700-4300 BCE: {in_mid}, in 9500-7000 BCE: {in_early}")

            # CE6 asymmetry ratio t-tests directly from NetCDF
            trop_b = (lat == 5.0) & (hemi > 0)
            A = hemi / (1.0 + hemi)
            eh = A[trop_b & (yr >= -9500) & (yr < -7000)]
            lh = A[trop_b & (yr >= -7000) & (yr <= 1900)]
            print(f"  CE6 NC counts (lat==5 & hemi>0): EH N={len(eh)} mean={eh.mean():.4f} sem={eh.std(ddof=1)/math.sqrt(len(eh)):.4f}; LH N={len(lh)} mean={lh.mean():.4f} sem={lh.std(ddof=1)/math.sqrt(len(lh)):.4f}")
            print(f"  CE6 NC EH vs LH: Welch p={stats.ttest_ind(eh, lh, equal_var=False).pvalue:.4f}")

            # CE5 prolonged episodes > 20 yr check
            prol = np.where(dur > 0)[0]
            print(f"  CE5 dur>0 rows: {len(prol)}, dur>0 match hypot(4.70,u_G) tol 0.05: {sum(abs(sig[i]/vssi[i]-u_prol)<0.05 for i in prol)}/{len(prol)}")

    # 4. Pure algebraic / statistical checks (independent of NetCDF)
    print("\nALGEBRAIC_CHECKS:")
    print(f"  CE1: (1.00-0.57)/0.57 = {Fraction(43,57)} = {43/57*100:+.4f}% (1.00/0.57={1/0.57:.4f}x) vs paper 43% (+{43/57*100-43:.2f} pp diff)")
    print(f"  CE2: 329+426+88={329+426+88} (vs 850, diff={850-(329+426+88)}); Fig8 7261 Tg S: trop={5058/7261*100:.2f}% nhet={1802/7261*100:.2f}% ice={202/7261*100:.2f}% shet={199/7261*100:.2f}%")
    print(f"  CE3: 736.7/5={736.7/5:.2f} vs 736.7/10={736.7/10:.2f}; FigS7a means: em={sum([73.9,87.7,63.8,85.5,79.7,64.9])/6:.2f} lt={sum([45.7,29.7,43.8,50.7,38.8,59.8])/6:.2f} drop={(sum([45.7,29.7,43.8,50.7,38.8,59.8])/sum([73.9,87.7,63.8,85.5,79.7,64.9])-1)*100:.1f}%")
    print(f"  CE3 true drop (55c vs 59c): {(2667.43/59)/(4565.30/55)*100-100:.2f}% (em={4565.30/55:.2f}, lt={2667.43/59:.2f})")
    print(f"  CE5 Table 3: Row3 9714-9678={9714-9678} (printed 37); Row8 9853-9833={9853-9833} (printed 21)")
    # CE6 from exact Fig. S10 legend (summary stats Welch & Student t-test)
    def t_from_stats(m1, s1, n1, m2, s2, n2):
        v1, v2 = s1*s1/n1, s2*s2/n2
        tw = (m1-m2)/math.sqrt(v1+v2)
        dfw = (v1+v2)**2 / (v1*v1/(n1-1) + v2*v2/(n2-1))
        pw = 2*stats.t.sf(abs(tw), dfw)
        sp2 = ((n1-1)*s1*s1 + (n2-1)*s2*s2)/(n1+n2-2)
        ts = (m1-m2)/math.sqrt(sp2*(1/n1+1/n2))
        ps = 2*stats.t.sf(abs(ts), n1+n2-2)
        return pw, ps
    pw_lh, ps_lh = t_from_stats(0.743, 0.012*math.sqrt(218), 218, 0.633, 0.053*math.sqrt(11), 11)
    pw_eh, ps_eh = t_from_stats(0.792, 0.016*math.sqrt(98), 98, 0.633, 0.053*math.sqrt(11), 11)
    print(f"  CE6 Fig S10 legend vs HolVol KT(11): LH Welch p={pw_lh:.4f} Student p={ps_lh:.4f}; EH Welch p={pw_eh:.4f} Student p={ps_eh:.4f}")
    print(f"  TOTAL_TIME: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(encoding="utf-8")
    main()
