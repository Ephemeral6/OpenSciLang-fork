"""Read-only text scan of the archived GlacierPINN code (nothing is imported or executed).

Usage: python -I -B check_code.py CODE_DIR [LOSSES_1D_PY]
CODE_DIR = unpacked Zenodo 10.5281/zenodo.13834016 code.zip (v1.0.1)
LOSSES_1D_PY = optional 1d_synthetic_experiment/losses_1d.py from GitHub viola1593/glacier_pinn @58a5d17
"""
import json, os, re, sys
sys.stdout.reconfigure(encoding="utf-8")
root = sys.argv[1]

def show(rel, pats, path=None):
    p = path or os.path.join(root, rel)
    with open(p, encoding="utf-8") as fh:
        lines = fh.read().splitlines()
    for i, ln in enumerate(lines, 1):
        if any(re.search(pt, ln) for pt in pats):
            print(f"  {rel}:{i}: {ln.strip()[:150]}")

print("[files in code.zip]")
allf = sorted(os.path.relpath(os.path.join(d, f), root).replace("\\", "/") for d, _, fs in os.walk(root) for f in fs)
print("  ", len(allf), "files; 1d_synthetic_experiment present:", any(f.startswith("1d_") for f in allf))

print("[Fourier B]")
show("model.py", [r"torch\.randn\(", r"gaussian_scale: float"])
show("model_config.yaml", [r"gaussian_scale", r"gaussian_mapping_dim", r"vel_lowerbound"])
print("[input features]")
show("model_config.yaml", [r"^\s+- (POINT_|slope|millan|beta|topo|area|dis_from)"])
print("[autograd columns in mass-conservation and smoothing losses]")
show("losses_new.py", [r"torch\.autograd\.grad\(", r"\)\[0\]\[:,self\.(x|y)_idx\]", r"div = "])
print("[velocity_loss sign handling]")
show("losses_new.py", [r"def velocity_loss", r"torch\.sign\(", r"abs\(v_surf\) < abs\(v_d\)", r"v_surf_sign \* v_d_sign"])
print("[zero-net SMB tuning]")
show("preprocessing/oggm_adaptions.py", [r"def gridded_oggm_mb_v16", r"np\.sum\(smb\)\*\*2", r"check_calib_params", r"np\.isclose\(np\.sum\(oggm_mb_on_z\)", r"y0=2017", r"v\.units = 'kg/year'", r"#\* rho"])
print("[create_dataset.ipynb]")
nb = json.load(open(os.path.join(root, "preprocessing/create_dataset.ipynb"), encoding="utf-8"))
for i, c in enumerate(nb["cells"]):
    s = "".join(c["source"])
    for ln in s.splitlines():
        if re.search(r"gridded_oggm_mb_v16|apparent_mb2014'\]\s*=|np\.tanh\(-4000\*x\+1\.5\)\*0\.45\+0\.55 for x in slope_vel_ratio\b", ln):
            print(f"  cell {i}: {ln.strip()[:150]}")
if len(sys.argv) > 2:
    print("[GitHub 1d_synthetic_experiment/losses_1d.py]")
    show("1d/losses_1d.py", [r"\)\[0\]\[:,self\.x_idx\]", r"div = "], path=sys.argv[2])
