import csv, datetime, hashlib, io, json, re, time, urllib.request, zlib

t0 = time.perf_counter()
h = {"User-Agent": "Mozilla/5.0 (OpenSciLang research verifier)"}

def fetch(url):
    return urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=30).read()

print("== 1. Crossref metadata & errata check (10.5194/asr-22-19-2025) ==")
cr = json.loads(fetch("https://api.crossref.org/works/10.5194/asr-22-19-2025"))["message"]
print(f"  Title: {cr.get('title')}")
print(f"  Journal: {cr.get('container-title')} | Vol {cr.get('volume')} pp. {cr.get('page')}")
print(f"  update-to: {cr.get('update-to')} | updated-by: {cr.get('updated-by')}")

print("\n== 2. Copernicus Supplement PDF (Table S1 Row 8) ==")
supp_url = "https://asr.copernicus.org/articles/22/19/2025/asr-22-19-2025-supplement.pdf"
supp = fetch(supp_url)
print(f"  Bytes: {len(supp)} | SHA-256: {hashlib.sha256(supp).hexdigest()}")

# Extract printable text from FlateDecode streams using pypdf/pdfplumber if available, else pure-stdlib zlib
extracted = ""
try:
    import pypdf
    reader = pypdf.PdfReader(io.BytesIO(supp))
    print(f"  Pages (pypdf): {len(reader.pages)}")
    p_texts = []
    for pi in range(min(3, len(reader.pages))):
        t = reader.pages[pi].extract_text() or ""
        p_texts.append((pi + 1, t))
    extracted = "\n".join(f"--- PAGE {p} ---\n{t}" for p, t in p_texts)
    for pi, t in p_texts:
        for line in t.splitlines():
            if any(k in line for k in ("1966", "1967", "1968", "15 Oct", "Oct 15", "25 Jan")):
                print(f"  P{pi}: {line}")
except ImportError:
    print("  pypdf not installed; trying pure-stdlib FlateDecode scan")
    chunks = []
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", supp, re.S):
        try:
            d = zlib.decompress(m.group(1))
            txt = "".join(chr(b) for b in d if 32 <= b < 127 or b in (10, 13))
            if "1967" in txt or "1966" in txt or "Oct" in txt:
                chunks.append(txt)
        except Exception:
            pass
    print(f"  Matching decompressed streams: {len(chunks)}")
    for ci, ch in enumerate(chunks[:3]):
        # Extract literal strings (...) inside BT..ET
        strs = re.findall(r"\(([^()\\]*(?:\\.[^()\\]*)*)\)", ch)
        joined = " ".join(strs)
        idx = joined.find("1967")
        if idx >= 0:
            print(f"  Stream {ci} around '1967': {joined[max(0, idx-120):idx+300]}")
        else:
            print(f"  Stream {ci} snippet: {joined[:250]}")

print("\n== 3. NOAA SPC Actual Tornado Database (1950-2024) ==")
csv_url = "https://www.spc.noaa.gov/wcm/data/1950-2024_actual_tornadoes.csv"
raw_csv = fetch(csv_url)
print(f"  Bytes: {len(raw_csv)} | SHA-256: {hashlib.sha256(raw_csv).hexdigest()}")

# Count tornadoes for 1966-10-15 and 1967-10-15 under all 3 time conventions:
# (a) CST local date (yr, mo, dy)
# (b) UTC date (CST + tz hours; tz=3 => UTC-6 => +6h; also check exact tz column)
# (c) 00:00 UT +- 12 h labeled by ending date D: [D-1 12:00 UT, D 12:00 UT)
counts_cst = {}
counts_utc = {}
counts_ctr00 = {}
total_rows = 0
for row in csv.DictReader(io.StringIO(raw_csv.decode("utf-8", "ignore"))):
    total_rows += 1
    yr = int(row["yr"])
    if yr not in (1966, 1967):
        continue
    mo, dy = int(row["mo"]), int(row["dy"])
    cst_date = f"{yr:04d}-{mo:02d}-{dy:02d}"
    counts_cst[cst_date] = counts_cst.get(cst_date, 0) + 1
    tz = row.get("tz", "3")
    tm = row.get("time", "12:00:00")
    try:
        hh, mm, ss = (int(x) for x in tm.split(":"))
    except Exception:
        hh, mm, ss = 12, 0, 0
    dt_local = datetime.datetime(yr, mo, dy, hh, mm, ss)
    # In SPC CSV: tz=3 means CST (UTC-6), tz=9 means GMT/UTC
    offset_h = 0 if tz == "9" else 6
    dt_utc = dt_local + datetime.timedelta(hours=offset_h)
    utc_date = dt_utc.strftime("%Y-%m-%d")
    counts_utc[utc_date] = counts_utc.get(utc_date, 0) + 1
    # [D-1 12:00 UT, D 12:00 UT) -> ending date D = (dt_utc + 12h).date()
    dt_ctr = dt_utc + datetime.timedelta(hours=12)
    ctr_date = dt_ctr.strftime("%Y-%m-%d")
    counts_ctr00[ctr_date] = counts_ctr00.get(ctr_date, 0) + 1

print(f"  Total CSV rows: {total_rows}")
for d in ["1966-10-14", "1966-10-15", "1966-10-16", "1967-10-14", "1967-10-15", "1967-10-16"]:
    print(f"  {d}: CST={counts_cst.get(d, 0):2d}, UTC={counts_utc.get(d, 0):2d}, UTC_ctr00(ending D)={counts_ctr00.get(d, 0):2d}")

# Also check total count for 1966-1967 Oct 15 and check 25 Jan 1967 (next row mentioned in revised.json)
for d in ["1967-01-24", "1967-01-25", "1967-01-26"]:
    print(f"  {d}: CST={counts_cst.get(d, 0):2d}, UTC={counts_utc.get(d, 0):2d}, UTC_ctr00(ending D)={counts_ctr00.get(d, 0):2d}")

print(f"\nTotal elapsed: {time.perf_counter() - t0:.2f}s")
