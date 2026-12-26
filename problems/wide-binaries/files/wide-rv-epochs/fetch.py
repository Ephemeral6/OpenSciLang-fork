"""Anonymous retrieval from the public Gaia ESA Archive, only on explicit request.
Raw projections stay in a private working directory. No asynchronous job URLs.
dainuofei with OpenAI Codex (GPT-6), CC BY 4.0.
"""

import argparse
import csv
import io
import subprocess
import zipfile
from pathlib import Path
from urllib.parse import urlencode

from data import FIELDS, HERE, SID, canonical, check, digest, load, read, select, verify

HOST = "https://gea.esac.esa.int"
TAP = HOST + "/tap-server/tap/sync"
DATALINK = HOST + "/data-server/data"


def post(url, payload):
    check(url in (TAP, DATALINK), "endpoint")
    p = subprocess.run(
        [
            "curl",
            "-q",
            "--proto",
            "=https",
            "--http1.1",
            "--silent",
            "--fail",
            "--connect-timeout",
            "35",
            "--max-time",
            "900",
            "--max-filesize",
            "24000000",
            "--retry",
            "2",
            "--retry-delay",
            "45",
            "--retry-max-time",
            "180",
            "--write-out",
            "%{http_code}",
            "--data-binary",
            "@-",
            url,
        ],
        cwd=Path.cwd(),
        input=urlencode(payload).encode("ascii"),
        capture_output=True,
        check=False,
    )
    code = p.stdout[-3:].decode("ascii", errors="replace")
    check(
        p.returncode == 0 and code == "200",
        f"archive request failed (curl {p.returncode}, HTTP {code}). Retry later with the same directory.",
    )
    return p.stdout[:-3]


def request(key, ids):
    table, fields = FIELDS[key]
    values = ",".join(str(int(i)) for i in ids)
    check(0 < len(ids) <= 30 and len(ids) == len(set(ids)), "batch")
    if table.startswith("gaiadr"):
        column = "dr3_source_id" if key == "edge" else SID
        query = f"SELECT {','.join(fields.split())} FROM {table} WHERE {column} IN ({values})"
        if key == "orbit":
            query += " AND solution_type='SB1'"
        content = post(
            TAP, dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC="1000", QUERY=query)
        )
    else:
        reply = post(
            DATALINK,
            dict(
                RELEASE="Gaia DR4",
                ID=values,
                RETRIEVAL_TYPE=table,
                VALID_DATA="false",
                DATA_STRUCTURE="DATAMODEL_GAIA",
                FORMAT="csv",
                USE_ZIP_ALWAYS="true",
            ),
        )
        with zipfile.ZipFile(io.BytesIO(reply)) as z:
            entries = z.infolist()
            check(len(entries) == 1 and entries[0].file_size < 50000000, "unexpected archive")
            content = z.read(entries[0])
    source = csv.DictReader(io.StringIO(content.decode("utf-8-sig")))
    check(set(fields.split()) <= set(source.fieldnames or ()), "columns changed: " + key)
    rows = list(source)
    check({int(r[SID]) for r in rows} <= set(ids), "unexpected ID")
    return rows


# Check each large batch before caching it. A failed later transfer need
# not force a new download of the first one. Keep the final full-file check.
BATCHES = {
    "spectrum": (
        "4e8a737ad1d79f30c128ef38cbc5b332e402e5c7037f9cf716c7ea30ecf23ed6",
        "af77d04354bd76d4fc83ead1389caadacbf9eca158f14b7cf552bc6953528b6c",
        "3ae2fa0037c1ef14cfae54106dbd0de5e840b300d7fa60336696a0297b3010a9",
    ),
    "epoch": (
        "cc137c4f097e7e75828552df34fe04f30d04db40838920efd366cefda77347bd",
        "b940c3ae6d01d3eeb708b9e5146c0d949081c33937642476a9db7affaf373f44",
        "54a04f5dc26cbbdc5a4366e33c1e24620e7e02d6111c1f6b1d78cb8fc727d68d",
    ),
}


def acquire(folder, key, batches):
    if key not in BATCHES:
        check(len(batches) == 1, "request count")
        return request(key, batches[0])
    check(len(batches) == len(BATCHES[key]), "unexpected number of batches")
    rows = []
    for i, ids in enumerate(batches):
        part = folder / f"{key}-{i + 1}.part"
        if part.exists():
            blob = part.read_bytes()
        else:
            blob = canonical(key, request(key, ids))
        check(digest(blob) == BATCHES[key][i], "changed input: " + part.name)
        if not part.exists():
            with part.open("xb") as f:
                f.write(blob)
        print("Checked batch", key, i + 1, flush=True)
        rows.extend(read(part))
    return rows


def obtain(folder, files, download=False):
    selection = select(files)
    folder = Path(folder).resolve()
    check(
        not folder.is_relative_to(Path(files).resolve()) and not folder.is_relative_to(HERE),
        "use a separate private directory",
    )
    if download:
        folder.mkdir(mode=0o700, parents=True, exist_ok=True)
    for key in sorted(FIELDS, key=lambda k: (FIELDS[k][0].startswith("gaiadr"), k == "spectrum")):
        path = folder / (key + ".csv")
        if path.exists():
            verify(key, path.read_bytes())
            continue
        check(download, "private input missing, no network requested: " + key)
        print("Requesting", key, flush=True)
        rows = acquire(folder, key, selection.batches(key))
        blob = canonical(key, rows)
        verify(key, blob)
        with path.open("xb") as f:
            f.write(blob)
        print("Stored private subset", key, len(rows))
    load(folder, files)
    print("Private inputs verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("--files", type=Path, default=HERE.parent)
    parser.add_argument("--download", action="store_true", help="request missing data from ESA")
    a = parser.parse_args()
    obtain(a.folder, a.files, a.download)
