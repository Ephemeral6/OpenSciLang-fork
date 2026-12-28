"""Fetch the named public pipe files from the Sapienza DNS database."""
from pathlib import Path
from urllib.request import urlopen
import hashlib
import sys

SITE = "https://newton.dma.uniroma1.it/pipe/"
CURRENT = dict(zip("BCDEFG", [500, 1140, 2000, 3000, 6000, 12000]))
OLD = dict(zip("ABCDEF", [180, 500, 1140, 2000, 3000, 6000]))
SENS = ["FY", "L", "LL"]
PROFILES = {k: f"stat_new/Pipe_profiles_Retau{n}.dat" for k, n in CURRENT.items()}
PROFILES.update({"C-"+k: f"stat_2025/Retau1140_{k}/Pipe_profile_Retau1140_{k}.dat" for k in SENS})
PROFILES.update({"2021-"+k: f"stat/Pipe_profiles_Retau{n}.dat" for k, n in OLD.items()})
BUDGET = {k: f"tke_2024/pipe_tke_budget_Retau{n}.dat" for k, n in CURRENT.items()}
GLOBAL = "stat_2025/flowprop_2025.dat"
FILES = [GLOBAL, *PROFILES.values(), *BUDGET.values(), "README.txt"]


def main(folder):
    for name in FILES:
        target = folder/name
        if not target.is_file():
            target.parent.mkdir(parents=True, exist_ok=True)
            try:
                with urlopen(SITE+name, timeout=25) as f:
                    blob = f.read(1 << 20)
                assert 300 < len(blob) < 1 << 20 and not blob.lstrip().startswith(b"<")
                target.write_bytes(blob)
            except Exception as e:
                print("Failed", name, str(e), flush=True)
                continue
        blob = target.read_bytes()
        print(name, len(blob), hashlib.sha256(blob).hexdigest(), flush=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
