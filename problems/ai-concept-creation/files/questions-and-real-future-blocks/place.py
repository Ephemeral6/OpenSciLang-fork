"""Place the archived measurements or results into existing sibling working copies.
Does not import study or participant programs. Refuses to replace existing unequal files."""
from pathlib import Path
import sys,json,hashlib
def place(mode,dest):
    assert mode in ("data","all")
    here=Path(__file__).resolve().parent
    m=json.loads((here/"manifest.json").read_bytes())
    count=0
    for d,entries in m.items():
        assert d in ("lessons-before-forecast","first-program-later-questions","hidden-error-direction")
        folder=Path(dest)/d
        assert folder.is_dir() and (folder/"guide.md").is_file()
        for f,h in entries.items():
            assert f==Path(f).name and f.endswith((".json",".csv"))
            if mode=="data" and f not in ("primary-live.json","secondary-live.json","live-receipt.json"):continue
            raw=(here/f).read_bytes()
            assert hashlib.sha256(raw).hexdigest()==h
            targets=[folder/f]
            if f.endswith("-live.json"):targets.append(Path(dest)/"first-program-later-questions"/f)
            for output in targets:
                if not output.exists():
                    with output.open("xb") as g:g.write(raw)
                assert output.read_bytes()==raw,output.name
            count+=1
    print("Verified and placed",count,"source files.")
if __name__=="__main__":place(*sys.argv[1:])
