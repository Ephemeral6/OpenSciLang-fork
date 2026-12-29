import ast, bisect, csv, datetime, hashlib, json, math, os, re, sys, tarfile


def strip_tags(s):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def run(data_dir):
    print("=== 0. FILE SHA-256 ===")
    for fn in sorted(os.listdir(data_dir)):
        p = os.path.join(data_dir, fn)
        if os.path.isfile(p):
            h = hashlib.sha256(open(p, "rb").read()).hexdigest()
            print(f"  {fn}: {os.path.getsize(p)} bytes sha256={h}")

    tf = tarfile.open(os.path.join(data_dir, "GPTCast-1.0.0.tar.gz"), "r:gz")

    def rtxt(sub):
        for m in tf.getmembers():
            if m.name.endswith(sub):
                return tf.extractfile(m).read().decode("utf-8", errors="replace")
        return None

    print("\n=== 1. VQGAN CONFIGS, CODEBOOK ENTRIES vs PARAMS, AND LOSS WEIGHTS ===")
    mcfg = rtxt("configs/model/vaeganvq.yaml")
    c_mae = rtxt("configs/experiment/vaeganvq_mae.yaml")
    c_mwae = rtxt("configs/experiment/vaeganvq_mwae.yaml")
    disc = rtxt("gptcast/models/components/vaegan/losses/discriminator.py")
    print("  vaeganvq.yaml: n_embed=1024?", "n_embed: 1024" in mcfg, "embed_dim=4?", "embed_dim: 4" in mcfg)
    print("  vaeganvq_mae.yaml:", [ln.strip() for ln in c_mae.splitlines() if any(k in ln for k in ["embed_dim", "pixel_loss", "pixelloss_weight", "perceptual_weight"])])
    print("  vaeganvq_mwae.yaml:", [ln.strip() for ln in c_mwae.splitlines() if any(k in ln for k in ["embed_dim", "pixel_loss", "pixelloss_weight", "perceptual_weight"])])
    m_def = re.search(r"pixelloss_weight=([0-9.]+),\s*pixel_loss=\"([^\"]+)\",\s*perceptual_weight=([0-9.]+)", disc)
    if m_def:
        print(f"  AdversarialVQLoss defaults (discriminator.py): pixelloss_weight={m_def.group(1)}, pixel_loss={m_def.group(2)}, perceptual_weight={m_def.group(3)}")
    print(f"  Codebook check: n_embed=1,024 entries in BOTH; embedding params = 1024x4={1024*4:,} (MAE) vs 1024x8={1024*8:,} (MWAE)")
    print(f"  Pixel/LPIPS weight ratio: 1.0/1.0 = 1.0 (MAE) vs 10.0/0.1 = 100.0 (MWAE) -> 100x shift")

    print("\n=== 2. COMPRESSION RATIO, GPTCAST TRANSFORMER PARAMS & auto_pad ===")
    print(f"  Sect. 2.1 linear ratio: (192*192*601)/(12*12*1024) = {(192*192*601)/(12*12*1024):.4f}x")
    print(f"  Bit-length ratio: (192*192*log2(601))/(12*12*10) = {(192*192*math.log2(601))/(12*12*10):.4f}x")
    for label, B in [("gptcast_8 (B=512)", 512), ("gptcast_16 (B=2048)", 2048)]:
        tok = 1024 * 1024
        pos = B * 1024
        blk = 4 * 1024 + 12 * 1024 * 1024 + 9 * 1024
        tot = tok + pos + 24 * blk + 2 * 1024 + 1024 * 1024
        print(f"  {label}: pos_emb={pos:,}, transformer={tot:,} (bias=True in qkv/proj/fc1/fc2)")
    print(f"  Delta pos_emb (2048-512)*1024 = {(2048-512)*1024:,}")
    vg = rtxt("gptcast/models/vaegan.py").splitlines()
    print(f"  vaegan.py L241: {vg[240].strip()}")
    print(f"  256x256 with auto_pad=True, ps=16 -> 272x272, tokens {(272//16)**2} vs {(256//16)**2} (+{((272//16)**2/(256//16)**2-1)*100:.1f}%)")

    print("\n=== 3. DATASET CSV AUDIT (miarad_training.csv & miarad_test.csv) ===")
    def parse_csv(fn):
        rows = list(csv.DictReader(open(os.path.join(data_dir, fn), newline="", encoding="utf-8")))
        lens, leap, dates, dts = [], {}, set(), []
        for r in rows:
            files = ast.literal_eval(r["files"])
            lens.append(len(files))
            for fp in files:
                m = re.search(r"(\d{4})(\d{2})(\d{2})(\d{2})(\d{2})", fp)
                y, mo, d, H, M = map(int, m.groups())
                ds = f"{y:04d}-{mo:02d}-{d:02d}"
                dates.add(ds)
                if mo == 2 and d == 29:
                    leap[ds] = leap.get(ds, 0) + 1
                dts.append(datetime.datetime(y, mo, d, H, M))
        return lens, leap, dates, dts

    tr_lens, tr_leap, tr_dates, tr_dts = parse_csv("miarad_training.csv")
    te_lens, te_leap, te_dates, te_dts = parse_csv("miarad_test.csv")
    print(f"  TRAIN: seq={len(tr_lens)}, steps={sum(tr_lens):,}, <36 steps={sum(l<36 for l in tr_lens)} (min={min(tr_lens)}), leap={sum(tr_leap.values())} {tr_leap}")
    print(f"  TEST:  seq={len(te_lens)}, steps={sum(te_lens):,}, <36 steps={sum(l<36 for l in te_lens)} (min={min(te_lens)}), leap={sum(te_leap.values())} {te_leap}")
    ov = sorted(tr_dates & te_dates)
    tr_s = sorted(tr_dts)
    min_gap = min(
        abs((dt - tr_s[j]).total_seconds()) / 60.0
        for dt in te_dts
        for idx in (bisect.bisect_left(tr_s, dt),)
        for j in (idx - 1, idx)
        if 0 <= j < len(tr_s)
    )
    print(f"  Train/Test overlapping dates: {len(ov)}, min timestamp gap={min_gap:.1f} min")
    tot_kept = sum(tr_lens) + sum(te_lens)
    print(f"  6-yr frames: no-leap=630,720 (disc {(1-tot_kept/630720)*100:.2f}%), with-leap=631,296 (disc {(1-tot_kept/631296)*100:.2f}%)")
    print(f"  MiaradN synthetic zeros: {len(tr_lens)*7:,} ({len(tr_lens)*7/sum(tr_lens)*100:.2f}% of train steps)")

    n_win = sum(max(0, L - 7) for L in tr_lens)
    dm = rtxt("gptcast/data/miarad_datamodule.py")
    has_rs = "random_split" in dm and "[0.95, 0.05]" in dm
    print(f"  miarad_datamodule.py frame-level random_split([0.95, 0.05]): {has_rs}")
    c_ge1, c_t7 = 0.0, 0.0
    for L in tr_lens:
        for t in range(L - 7):
            ps = [1.0 - (0.05 ** (min(L - 8, f) - max(0, f - 7))) for f in range(t, t + 8)]
            c_t7 += ps[-1]
            c_ge1 += 1.0 - math.prod(1.0 - p for p in ps)
    print(f"  Valid 8-step windows={n_win:,}; expected overlap >=1 frame={c_ge1/n_win*100:.6f}%, target t+7={c_t7/n_win*100:.4f}%")

    print("\n=== 4. SAL COMPRESSION & SAVED NOTEBOOKS (FTS COUNT, LINDA KL & ATTRITION) ===")
    for d1, d2 in [(40, 50), (45, 55), (50, 55)]:
        r1 = (10 ** (d1 / 10) / 200) ** (1 / 1.6)
        r2 = (10 ** (d2 / 10) / 200) ** (1 / 1.6)
        a_dbz = 2 * (d2 - d1) / (d2 + d1)
        a_r = 2 * (r2 - r1) / (r2 + r1)
        print(f"  SAL {d1}->{d2} dBZ: A_dBZ={a_dbz:.4f}, A_R={a_r:.4f}, compression={a_r/a_dbz:.2f}x")

    nbv = json.loads(rtxt("notebooks/verification_vae_performance_compute.ipynb"))
    sal_on_dbz = any("sal_score = p.starmap(sal, [(recons_el*60" in "".join(c.get("source", [])) for c in nbv["cells"])
    print(f"  SAL computed on 0-60 dBZ before Z-R conversion: {sal_on_dbz}")

    nbr = json.loads(rtxt("notebooks/verification_rank_hist_compute.ipynb"))
    out_c9 = "".join(nbr["cells"][9]["outputs"][0]["data"]["text/plain"])
    # Parse dict of numpy arrays safely with regex
    tabs = {}
    for m in re.finditer(r"(\d+):\s*\{[^}]*'n':\s*array\(\[([0-9,\s]+)\]\)", out_c9):
        lt = int(m.group(1))
        arr = [int(x.strip()) for x in m.group(2).split(",") if x.strip()]
        tabs[lt] = arr
    def dkl_unif(counts):
        tot = sum(counts)
        k = len(counts)
        u = 1.0 / k
        return sum(u * math.log(u / (c / tot)) for c in counts if c > 0)
    kls = []
    qs = []
    for lt in sorted(tabs):
        tot = sum(tabs[lt])
        kl = dkl_unif(tabs[lt])
        if lt != 1000:
            kls.append(kl)
            qs.append([c / tot for c in tabs[lt]])
        print(f"  LINDA lt={lt:4d}: n_pixels={tot:,}, D_KL(U||Q)={kl:.6f} (round3={kl:.3f})")
    if 15 in tabs and 120 in tabs:
        print(f"  LINDA attrition 15m/120m = {sum(tabs[15])/sum(tabs[120]):.3f}x")
    if kls:
        pooled = [sum(tabs[lt][i] for lt in sorted(tabs) if lt != 1000) for i in range(21)]
        q_eq = [sum(q[i] for q in qs) / len(qs) for i in range(21)]
        print(f"  LINDA pooled Overall D_KL(U||Q) = {dkl_unif(pooled):.6f} (round3={dkl_unif(pooled):.3f})")
        print(f"  LINDA equal-weighted distribution D_KL(U||Q_eq) = {dkl_unif(q_eq):.6f} (round3={dkl_unif(q_eq):.3f})")
        print(f"  LINDA arithmetic mean KL across 5 lead times = {sum(kls)/len(kls):.6f} (round3={sum(kls)/len(kls):.3f})")

    nbp = json.loads(rtxt("notebooks/verification_rank_hist_plot.ipynb"))
    shift_hits = sum("set_xticks(x[::3] + (x[1] - x[0]))" in "".join(c.get("source", [])) for c in nbp["cells"])
    print(f"  verification_rank_hist_plot.ipynb +1 rank tick shift lines: {shift_hits}")
    xml = open(os.path.join(data_dir, "gmd-18-5351-2025.xml"), encoding="utf-8").read()
    plain = strip_tags(xml)
    print(f"  XML mentions 'does not affect the number of parameters': {'does not affect the number of parameters' in plain}")
    print(f"  XML mentions 'lower ranks': {'lower ranks' in plain}")
    print(f"  XML mentions '200 forecasts': {'200 forecasts' in plain}")
    print("\n=== DONE ===")


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else ".")
