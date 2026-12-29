import hashlib, json, math, re, time, urllib.request

t0 = time.perf_counter()
hdr = {"User-Agent": "Mozilla/5.0 (OpenSciLang verifier)"}

print("== 1. Crossref & NCBI PMC10180394 Full-Text XML (10.3390/nano13091548) ==")
cr = json.loads(urllib.request.urlopen(urllib.request.Request("https://api.crossref.org/works/10.3390/nano13091548", headers=hdr), timeout=20).read())["message"]
print(f"  Title: {cr.get('title')} | Vol {cr.get('volume')}({cr.get('issue')}), {cr.get('page')} | update-to={cr.get('update-to')} | updated-by={cr.get('updated-by')}")
xb = urllib.request.urlopen(urllib.request.Request("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC10180394&retmode=xml", headers=hdr), timeout=25).read()
print(f"  PMC10180394 XML: {len(xb)} B | SHA-256: {hashlib.sha256(xb).hexdigest()}")
plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xb.decode("utf-8", "ignore")))
for lab, pat in [
    ("eight-fold", r"eight[- ]fold"),
    ("twelve-fold", r"twelve[- ]fold"),
    ("50000 terms", r"50[,\s]?000"),
    ("Curzon-Ahlborn", r"Curzon.{0,10}Ahlborn"),
    ("Fig 7 monolayer=CA", r"monolayer case, the EMP is identical to the Curzon"),
]:
    print(f"  XML[{lab}]: {'FOUND' if re.search(pat, plain, re.I) else 'MISS'}")

print("\n== 2. Independent Landau-Level Sum vs Eq. (12) Integral & Golden-Section Max ==")
def phi_eq12(N, T):
    w = 4.0 * math.gamma(1.0 + 2.0 / N) * (T ** (2.0 / N))
    return (2.0 / N) * w / (4.0 * (N - 1) + w)

def phi_landau(N, T, zero_deg=None, n_max=50000):
    z = float(4 * N if zero_deg is None else zero_deg)
    s = 0.0
    e_first = math.sqrt(math.factorial(N))
    for n in range(N, n_max):
        f = math.sqrt(math.prod(n - k for k in range(N)))
        if (f - e_first) / T > 60.0:
            break
        bf = math.exp(-f / T)
        z += 4.0 * bf
        s += 4.0 * (f / T) * bf
    return s / z

def max_power_emp(phi_fn, N, q, tratio):
    # Units: delta_N(B2) = 1, k_B = 1; alpha_l=alpha_h=tau_l=tau_h=1 => e = exp(-1)
    e = math.exp(-1.0)
    Tl = 1.0 / q
    Th = Tl / tratio
    def P(r):
        TB = (Tl * (1.0 - e) / r + e * Th * (1.0 - e)) / (1.0 - e * e)
        TC = Th + (TB - Th) * e
        return (1.0 - r) * (TC * phi_fn(N, TC) - TB * phi_fn(N, TB))
    # Coarse 400-pt scan then golden-section refinement (independent of ternary search)
    n_grid = 400
    best_i = max(range(1, n_grid), key=lambda i: P(tratio + (1.0 - tratio) * i / n_grid))
    a = tratio + (1.0 - tratio) * (best_i - 1) / n_grid
    b = tratio + (1.0 - tratio) * (best_i + 1) / n_grid
    invphi = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - invphi * (b - a)
    d = a + invphi * (b - a)
    fc, fd = P(c), P(d)
    for _ in range(60):
        if fc < fd:
            a, c, fc = c, d, fd
            d = a + invphi * (b - a)
            fd = P(d)
        else:
            b, d, fd = d, c, fc
            c = b - invphi * (b - a)
            fc = P(c)
    return 1.0 - 0.5 * (a + b)

print("  Fig. 2 check at k_BT = 16 delta_N:")
for N in (1, 2, 3):
    u12 = 16.0 * phi_eq12(N, 16.0)
    u4n = 16.0 * phi_landau(N, 16.0, 4 * N)
    ulit = 16.0 * phi_landau(N, 16.0, 8 * N - 4)
    extra = f" | 16-zero={16.0 * phi_landau(N, 16.0, 16):.2f}" if N == 2 else ""
    print(f"    N={N}: Eq12={u12:.2f}, sum(4N)={u4n:.2f}, Eq8_lit={ulit:.2f}{extra}")

print("\n  EMP table (Eq.12 / Landau-sum 4N):")
print("    q  | Tl/Th |   CA   |       N=1       |       N=2       |       N=3")
for q in (1, 5, 20):
    for tr in (0.1, 0.5):
        ca = 1.0 - math.sqrt(tr)
        vals = [(max_power_emp(phi_eq12, N, q, tr), max_power_emp(phi_landau, N, q, tr)) for N in (1, 2, 3)]
        assert abs(vals[0][0] - ca) < 1e-6
        s = " | ".join(f"{a:.4f} / {b:.4f}" for a, b in vals)
        print(f"   {q:2d}  |  {tr:.1f}  | {ca:.4f} | {s}")

lit20 = [max_power_emp(lambda N, T: phi_landau(N, T, 8 * N - 4), N, 20, 0.1) for N in (1, 2, 3)]
bi16 = max_power_emp(lambda N, T: phi_landau(N, T, 16), 2, 20, 0.1)
low_mono = max_power_emp(phi_landau, 1, 20, 0.02)
print(f"\n  q=20, Tl/Th=0.1: Eq.8 literal (8N-4) = {[round(x,4) for x in lit20]} | bilayer 16-zero = {bi16:.4f}")
print(f"  q=20, Tl/Th=0.02: monolayer sum = {low_mono:.4f} vs CA = {1-math.sqrt(0.02):.4f}")

print(f"\nTotal elapsed: {time.perf_counter()-t0:.2f}s")
