"""Read the human-readable source listing and recreate the exact local replay input.
This script does not import, evaluate or run any participant program."""
from pathlib import Path
import hashlib,json

def main():
    manifest=json.loads(Path("reviewed.json").read_bytes())
    lines=Path("programs.txt").read_text(encoding="utf8").split("\n")
    assert lines.pop()==""
    files={}
    i=0
    while i<len(lines):
        assert lines[i].startswith("##### ")
        rec=json.loads(lines[i][6:])
        name=rec["name"]
        count=rec["lines"]
        assert name in manifest and name not in files
        assert 0<count<=len(lines)-i-1
        body=lines[i+1:i+1+count]
        assert all("\r" not in x for x in body)
        windows=set(rec["crlf"])
        eol=rec["newline_at_end"]
        value="".join(line+("" if j==count-1 and not eol else ("\r\n" if j in windows else "\n")) for j,line in enumerate(body))
        assert hashlib.sha256(value.encode("utf8")).hexdigest()==manifest[name],name
        files[name]=value
        i+=count+1
    assert set(files)==set(manifest)
    packet=dict(sha256=manifest,files=files)
    data=(json.dumps(packet,ensure_ascii=False,indent=1)+"\n").encode("utf8")
    target=Path("packet.json")
    if not target.exists():
        with target.open("xb") as f:f.write(data)
    assert target.read_bytes()==data
    print(len(files),"sources reconstructed and matched")
if __name__=="__main__":main()
