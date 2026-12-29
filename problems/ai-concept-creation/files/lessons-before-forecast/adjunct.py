"""Recover checks for the extra Z3 hypothesis from the unchanged previous archive."""
from pathlib import Path
import sys,hashlib
checks={
  "beyond.py": "ea1a86f64e1580ac0453d111b5d1bde171250ad4e0338bc4fdcb48ad3604da3e",
  "validate_beyond.py": "67e7e2a308fb894ee2edd41bef8cf86fb95eba7a735944491a21460a762340d6",
  "factorial.json": "488c0c3c165eac36bd17cd43bef6f2e87f9473e6465f6807710892099f475fe5"
}
if __name__=="__main__":
    src=Path(sys.argv[1]) if len(sys.argv)>1 else Path("..","unasked-covariance")
    for name,h in checks.items():
        p=Path(name)
        if not p.exists():
            data=(src/name).read_bytes()
            assert hashlib.sha256(data).hexdigest()==h
            with p.open("xb") as f:f.write(data)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    print("Verified",len(checks),"files from unasked-covariance")
