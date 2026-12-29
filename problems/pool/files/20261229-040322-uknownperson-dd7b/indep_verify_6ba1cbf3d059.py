import base64, hashlib, json, math, time, urllib.request

t0 = time.perf_counter()
h = {"User-Agent": "Mozilla/5.0 (OpenSciLang research verifier)"}

def gh_blob(repo, path, ref):
    url = f"https://api.github.com/repos/{repo}/contents/{path}?ref={ref}"
    j = json.loads(urllib.request.urlopen(urllib.request.Request(url, headers=h), timeout=20).read())
    return base64.b64decode(j["content"])

print("== 1. Exact 256^3 & 65536^3 circuit(i,r1,r2) = i*(r1+r2) censuses ==")
w8 = [min(s + 1, 511 - s) for s in range(511)]
assert sum(w8) == 65536
tot8 = 256 ** 3

# Regime 2: circuit14 u8 exit status & const14
u8_fits = sum(w8[s] for s in range(511) for i in range(256) if i * s <= 255)
u8_ov = tot8 - u8_fits
eq14 = sum(w8[s] for s in range(511) for i in range(256) if i * s == 14)
print(f"  u8^3->u8: fits={u8_fits} ({100*u8_fits/tot8:.6f}%), ov={u8_ov} ({100*u8_ov/tot8:.6f}%), const14 eq={eq14}, fail={tot8-eq14}")

# Regime 2: circuit_io B1-B4 framing checks
print(f"  B2 0x02fc0000 LE={int.from_bytes(bytes.fromhex('02fc0000'),'little')} (err={int.from_bytes(bytes.fromhex('02fc0000'),'little')-130050})")
b_ws = b"2 3 4\n"
print(f"  B3 '2 3 4\\n' -> {b_ws[0]*(b_ws[1]+b_ws[2])} V (LE { (b_ws[0]*(b_ws[1]+b_ws[2])).to_bytes(4,'little').hex() })")
b_csv = b"10,20,30"
print(f"  B3 '10,20,30' -> {b_csv[0]*(b_csv[1]+b_csv[2])} V (LE { (b_csv[0]*(b_csv[1]+b_csv[2])).to_bytes(4,'little').hex() })")
raw_max = (130050).to_bytes(4, "little")
print(f"  B4 130050 LE={raw_max.hex()} -> BE u32={int.from_bytes(raw_max,'big')}, LE u16={int.from_bytes(raw_max[:2],'little')}")

# Regime 3: W1-W6 weakening censuses & slack
w1 = sum(w8[s] for s in range(511) for i in range(256) if 0 != i * s)
w1b = 255 * sum(1 for r1 in range(256) for r2 in range(256) if r1 != r1 + r2)
w2 = 255 * sum(1 for r1 in range(256) for r2 in range(256) if max(r1, r2) != r1 + r2)
w3 = sum(w8[s] for s in range(511) for i in range(256) if i * (s & 255) != i * s)
w5 = sum(w8[s] for s in range(511) for i in range(256) if (i * s) // 2 != i * s)
w6 = sum(w8[s] for s in range(511) for i in range(256) if (i * s) & 1 != i * s)
print(f"  W1={w1}, W1b={w1b}, W2={w2}, W3={w3}, W5={w5}, W6={w6}")
print(f"  Slack: series u16={65535/510:.4f}x, voltage u32={(2**32-1)/(255*65535):.4f}x, circuit u32={(2**32-1)/130050:.4f}x, v/c={(255*65535)/130050:.4f}x")

# Regime 4: I1-I5 & overflow atlas
zero_n = sum(w8[s] for s in range(511) for i in range(256) if i * s == 0)
im = {i * s for i in range(256) for s in range(511)}
first_unreach = next(v for v in range(130051) if v not in im)
print(f"  I2 zeros={zero_n} ({100*zero_n/tot8:.6f}%), I5 |Im|={len(im)} ({100*len(im)/130051:.6f}%), first_unreach={first_unreach}")

ov_i16 = sum(w8[s] for s in range(511) for i in range(256) if i * s > 32767)
ov_u16 = sum(w8[s] for s in range(511) for i in range(256) if i * s > 65535)
ov_u16_w0 = sum(w8[s] for s in range(1, 511) for i in range(1, 256) if i * s >= 65536 and (i * s) % 65536 == 0)
ov_u16_w1 = sum(w8[s] for s in range(1, 511) for i in range(1, 256) if i * s >= 65536 and (i * s) % 65536 == 1)
print(f"  u8^3->i16 ov={ov_i16} ({100*ov_i16/tot8:.6f}%), u8^3->u16 ov={ov_u16} ({100*ov_u16/tot8:.6f}%), wrap0={ov_u16_w0}, wrap1={ov_u16_w1}")
print(f"  min u16 wrap check: 198*(76+255)={198*(76+255)} mod 65536={(198*(76+255))%65536}")

# u16^3 -> u32 / i32 closed-form sum over s=1..131070
ov_u32 = 0
ov_i32 = 0
U32M = (1 << 32) - 1
I32M = (1 << 31) - 1
for s in range(1, 131071):
    ws = s + 1 if s <= 65535 else 131071 - s
    c32 = 65535 - (U32M // s)
    if c32 > 0:
        ov_u32 += ws * c32
    ci32 = 65535 - (I32M // s)
    if ci32 > 0:
        ov_i32 += ws * ci32
tot16 = 65536 ** 3
print(f"  u16^3->i32 ov={ov_i32} ({100*ov_i32/tot16:.6f}%), u16^3->u32 ov={ov_u32} ({100*ov_u32/tot16:.6f}%)")
print(f"  min u32 wrap check: 33025*(64517+65535)={33025*(64517+65535)} mod 2^32={(33025*(64517+65535))%(1<<32)}")
# Check 2^32+1, +2, +3 prime factorizations have no factorization a*b with a<=65535, b<=131070
for rem in (0, 1, 2, 3, 4):
    val = (1 << 32) + rem
    found = None
    lo_i = max(1, (val + 131069) // 131070)
    for i in range(lo_i, 65536):
        if val % i == 0:
            found = (i, val // i)
            break
    print(f"  2^32+{rem} ({val}): factor in u16 x [0..131070] = {found}")

# Regime 5: negative controls & endian palindrome
print(f"  endian palindrome 0x00010100 = {0x00010100} in Im(circuit)? {0x00010100 in im}")

print("\n== 2. Live Ephemeral6/OpenSciLang@dea53ea7 checksum spot checks ==")
ref = "dea53ea70f3f1f57a81ec39327fe5f5a7d858c6b"
for rel in [
    "kernel/proofs/Lib.antt",
    "kernel/machine/src/main.rt",
    "kernel/machine/proofs/Guarantee.antt",
    "kernel/runtime/src/main.rt",
    "kernel/runtime/specs/Lib.antt",
    "kernel/runtime/proofs/Guarantee.antt",
    "kernel/audit.py",
]:
    try:
        raw = gh_blob("Ephemeral6/OpenSciLang", rel, ref)
        sha = hashlib.sha256(raw).hexdigest()
        print(f"  {rel}: {len(raw)} B | SHA-256: {sha}")
        txt = raw.decode("utf-8", "ignore")
        if rel == "kernel/runtime/specs/Lib.antt":
            for i, l in enumerate(txt.splitlines(), 1):
                if "reply" in l:
                    print(f"    L{i}: {l.strip()}")
        elif rel == "kernel/runtime/proofs/Guarantee.antt":
            for i, l in enumerate(txt.splitlines(), 1):
                if "total" in l or "detaches" in l:
                    print(f"    L{i}: {l.strip()}")
        elif rel == "kernel/proofs/Lib.antt":
            for i, l in enumerate(txt.splitlines(), 1):
                if "split_voltage" in l or "default_tactic" in l:
                    print(f"    L{i}: {l.strip()}")
        elif rel == "kernel/audit.py":
            for i, l in enumerate(txt.splitlines(), 1):
                if "sys.path" in l or "No bootstrap evidence" in l:
                    print(f"    L{i}: {l.strip()}")
    except Exception as e:
        print(f"  {rel}: ERR {e}")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
