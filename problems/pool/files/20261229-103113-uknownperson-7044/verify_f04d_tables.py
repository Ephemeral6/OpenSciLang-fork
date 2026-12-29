"""Independent verification of Guinaldo et al. (2023) Ocean Sci. 19, 629-647 XML quotes and table arithmetic."""

import pathlib, re, sys

xml_path = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("os-19-629-2023.xml")
xml = xml_path.read_text(encoding="utf-8")

def clean(s):
    return " ".join(re.sub(r"<[^>]+>", " ", s).split())

plain = clean(xml)

print("=== 1. Key XML passages & figure labels ===")
for lab, pat in [
    ("Lv_226", r"2\.26\s*MJ"),
    ("delta_q_gkg", r"g\s*kg"),
    ("COARE30", r"COARE\s*3\.0"),
    ("unchanged_SST", r"assuming an unchanged SST"),
    ("125_CTL", r"mean value over the summer is 125"),
    ("mean_anom_52_47_125", r"mean anomaly was 52"),
    ("156_158", r"156\.7|158"),
    ("sec5_39", r"reaching 3\.9"),
    ("sec5_15", r"mean summer anomaly of 1\.5"),
    ("sec5_12", r"mean SST anomaly is 1\.2"),
    ("33d", r"33\s*d\s*split"),
    ("fig5_cap", r"surface solar radiation anomaly, \(b\) 10\s*m wind"),
    ("fig5b_43", r"Fig\.\s*5b"),
    ("spearman_06", r"Spearman coefficient of 0\.6"),
    ("neg_corr_442", r"negative correlation between wind speed and SST"),
    ("pearson_090", r"0\.90"),
    ("clim_1982", r"1982.2011"),
    ("clim_1991", r"1991.2020"),
    ("temp_std", r"temporal standard deviation"),
    ("EC_22_aug", r"maximum anomaly of 2\.2"),
]:
    m = re.search(pat, plain, re.I)
    print(f"[{lab}]:", plain[max(0, m.start()-40):min(len(plain), m.end()+140)][:220] if m else "NOT FOUND")

print("\n=== 2. Check all figure filenames & captions for A3 ===")
for fm in re.finditer(r"os-19-629-2023-f\d+\.png", xml):
    s = clean(xml[max(0, fm.start()-20):min(len(xml), fm.end()+300)])
    if any(k in s.lower() for k in ["sensitivity", "latent", "sensible", "hus", "t2m", "windspeed", "a3"]):
        print(" ", fm.group(0), ":", s[:160])

print("\n=== 3. Table 1 & Table 2 arithmetic ===")
# Print table captions/rows from oasis/html
for tm in re.finditer(r"<table-wrap[^>]*>.*?</table-wrap>", xml, re.S):
    blk = tm.group(0)
    txt = clean(blk)
    if "19.2" in txt or "18.7" in txt:
        print("TABLE:", txt[:500])

# Latent heat of vaporization Lv = 2.501 - 0.00237 * T (MJ kg^-1)
for T in (17.6, 28.3):
    lv = 2.501 - 0.00237 * T
    rel = (2.26 - lv) / lv * 100.0
    print(f"T={T} C: Lv(COARE)={lv:.4f} MJ/kg, (2.26 - Lv)/Lv = {rel:.2f}%")
print("Literal unit factor (MJ->J * g/kg->kg/kg) = 1e6 * 1e3 = 1e9; (2.26/2.45*...):")
# Check ratio 2.26 / (2.501 - 0.00237*20) or with g/kg
lv_20 = 2.501 - 0.00237 * 20.0
print(f"  2.26e6 / 2.4536e6 = {2.26/lv_20:.4f}; literal (rho_w=1025 vs rho_a=1.296): {1025/1.296:.2f} -> *1000 = {1025/1.296*1000:.3e}")

# Table 1 vs Table 2 subset max checks (rounding +-0.05 C)
print("EC max SST: Table 2 (19.2) - Table 1 (18.7) =", round(19.2 - 18.7, 2), "min possible after +-0.05 rounding =", round(19.15 - 18.75, 2))
print("BB max SST: Table 2 (22.2) - Table 1 (21.8) =", round(22.2 - 21.8, 2), "min possible after +-0.05 rounding =", round(22.15 - 21.85, 2))

# EC 70% weekly change: p = (1.5 - 0.7) -> wait: 0.7 / (1.5 - 0.7) = 87.5%
# Rounding bounds: numerator in [0.65, 0.75], denom (1.5-0.7) in [0.70, 0.90]
p_nom = 0.7 / (1.5 - 0.7) * 100.0
p_lo = 0.65 / 0.90 * 100.0
p_hi = 0.75 / 0.70 * 100.0
print(f"EC weekly change: nom={p_nom:.1f}%, rounding interval=[{p_lo:.1f}%, {p_hi:.1f}%] (excludes 70%!)")
# BB & NWM controls
print(f"BB weekly change: 0.2 / (1.2 - 0.2) = {0.2/1.0*100:.1f}%")
print(f"NWM weekly change: 0.4 / (3.1 - 0.4) = {0.4/2.7*100:.1f}%")

# Heatwave day counts
print("15-19 Jun (5) + 11-25 Jul (15) + 31 Jul-13 Aug (14) =", 5 + 15 + 14, "days")
print("15-19 Jun (5) + 12-25 Jul (14) + 31 Jul-13 Aug (14) =", 5 + 14 + 14, "days")
# Mixed layer integral check: 96.1 W m^-2 over 92 days, h = 12.5 m, rho*c = 1025*3985
dt_92 = 96.1 * 92 * 86400 / (1025 * 3985 * 12.5)
print(f"96.1 W m^-2 * 92 d / (1025*3985*12.5) = {dt_92:.2f} C")
