import json
import math
import os
import pathlib
import random
from collections import Counter

REPO = pathlib.Path(os.environ.get("OPENSCI_REPO") or os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", "..", "..")))
CORPUS_PATH = REPO / "problems" / "oracle-bones" / "data" / "corpus.json"
OUT_2999_PATH = REPO / "problems" / "oracle-bones" / "files" / "20261226-153126-gavinnull-2999" / "output.json"

SIZES = (1, 2, 4, 8)
SAME = 0.6
QUESTIONS = 600
LAMBDAS = [0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 3.0, 5.0]


def stratum(piece):
    if piece.startswith("HD"):
        return "HD"
    if piece.startswith("H"):
        num = int("".join(c for c in piece[1:] if c.isdigit()))
        if 1 <= num <= 19753:
            return "P1"
        if 19754 <= num <= 22536:
            return "P1附"
        if 22537 <= num <= 26878:
            return "P2"
        if 26879 <= num <= 31968:
            return "P3"
        if 31969 <= num <= 35342:
            return "P4"
        if 35343 <= num <= 39476:
            return "P5"
    raise ValueError(f"Unknown piece: {piece}")


def words(line):
    return set(line) - {"□", "◎"}


def alike(a, b):
    return len(a & b) >= SAME * len(a | b)


def load_examples(pieces, deciphered):
    occ = {}
    for piece, lines in pieces:
        for line in lines:
            for ch in dict.fromkeys(line):
                if ch != "□" and (len(ch) == 1 if deciphered else ch.startswith("[")):
                    hidden = ["◎" if c == ch else c for c in line]
                    occ.setdefault(ch, []).append((piece, hidden, frozenset(words(hidden))))
    out = {}
    for ch, rows in occ.items():
        keep = out[ch] = []
        keep_pieces = set()
        for row in rows:
            if row[0] not in keep_pieces and not any(alike(row[2], old[2]) for old in keep):
                keep.append(row)
                keep_pieces.add(row[0])
    return out


def pick(rng, rows, n, taken, taken_pieces):
    got = []
    got_pieces = set()
    for row in rng.sample(rows, len(rows)):
        p = row[0]
        if p in taken_pieces or p in got_pieces:
            continue
        if not any(alike(row[2], old[2]) for old in taken) and not any(alike(row[2], old[2]) for old in got):
            got.append(row)
            got_pieces.add(p)
            if len(got) == n:
                return got
    return []


def make_questions(rng, occ, size, n=QUESTIONS):
    pool = sorted(c for c, rows in occ.items() if 2 * size <= len(rows) < 4 * size)
    qs = []
    while len(qs) < n:
        for ch in rng.sample(pool, len(pool))[:n - len(qs)]:
            own = rng.sample(occ[ch], 2 * size)
            groups, taken = [own[size:]], list(own)
            taken_pieces = {r[0] for r in taken}
            for other in rng.sample(pool, len(pool)):
                if len(groups) == 5:
                    break
                got = pick(rng, occ[other], size, taken, taken_pieces) if other != ch else []
                if got:
                    groups.append(got)
                    taken += got
                    taken_pieces.update(r[0] for r in got)
            if len(groups) < 5:
                raise ValueError("Not enough inscriptions")
            order = rng.sample(range(5), 5)
            show = lambda rows: [(p, line, line.index("◎")) for p, line, _ in rows]
            qs.append({
                "ch": ch,
                "given": show(own[:size]),
                "choices": [show(groups[k]) for k in order],
                "ans": order.index(0),
            })
    return qs, len(pool)


def feat_neigh(ctxs):
    f = Counter()
    for _, line, i in ctxs:
        for d in (-2, -1, 1, 2):
            j = i + d
            ch = line[j] if 0 <= j < len(line) else ("^" if j < 0 else "$")
            if ch != "□":
                f[(d, ch)] += 1 if abs(d) == 1 else 0.5
    return f


def feat_whole(ctxs):
    f = Counter()
    for _, line, _ in ctxs:
        for ch in words(line):
            f[ch] += 1
    return f


def idf_weights(bags):
    df = Counter(k for b in bags for k in b)
    n = len(bags)
    return {k: math.log(1 + n / v) for k, v in df.items()}


def cos_idf(a, b, w):
    va = {k: math.sqrt(v) * w.get(k, 1.0) for k, v in a.items()}
    vb = {k: math.sqrt(v) * w.get(k, 1.0) for k, v in b.items()}
    dot = sum(v * vb[k] for k, v in va.items() if k in vb)
    na = math.sqrt(sum(v * v for v in va.values()))
    nb = math.sqrt(sum(v * v for v in vb.values()))
    return dot / (na * nb) if na and nb else 0.0


def cos_plain(a, b):
    dot = sum(v * b[k] for k, v in a.items() if k in b)
    na = math.sqrt(sum(v * v for v in a.values()))
    nb = math.sqrt(sum(v * v for v in b.values()))
    return dot / (na * nb) if na and nb else 0.0


def tie_score(scores, ans, tol=1e-12):
    m = max(scores)
    best = [i for i, v in enumerate(scores) if m - v <= tol]
    return (1.0 / len(best)) if ans in best else 0.0


def main():
    pieces = json.loads(CORPUS_PATH.read_text(encoding="utf-8"))
    ref = json.loads(OUT_2999_PATH.read_text(encoding="utf-8"))

    # 1. Check piece counts & strata
    p_map = {p: stratum(p) for p, _ in pieces}
    counts = Counter(p_map.values())
    print(f"=== 1. CORPUS & STRATA === total={len(pieces)}, counts={dict(sorted(counts.items()))}")
    exp_counts = {"P1": 5998, "P2": 1294, "P3": 808, "P4": 807, "P1附": 643, "P5": 363, "HD": 164}
    assert len(pieces) == 10077
    assert dict(counts) == exp_counts, f"mismatch: {counts} vs {exp_counts}"

    # Shuffled negative control map (fixed seed)
    rng_sh = random.Random(20261226)
    p_keys = sorted(p_map.keys())
    p_vals = [p_map[k] for k in p_keys]
    rng_sh.shuffle(p_vals)
    sh_map = dict(zip(p_keys, p_vals))

    # 2. Precompute questions & U, S, S_sh scores for Set 1 and Set 2
    occ_d = load_examples(pieces, True)
    occ_u = load_examples(pieces, False)

    all_cells = []
    for snum in (1, 2):
        for dec in (True, False):
            occ = occ_d if dec else occ_u
            for size in SIZES:
                qs, nchars = make_questions(random.Random(f"{snum}-{size}-{dec}"), occ, size)
                rows = []
                u_first = 0
                for q in qs:
                    groups = [q["given"], *q["choices"]]
                    nb = [feat_neigh(g) for g in groups]
                    wh = [feat_whole(g) for g in groups]
                    wn, ww = idf_weights(nb), idf_weights(wh)
                    u_sc = [cos_idf(nb[0], b, wn) + cos_idf(wh[0], c, ww) for b, c in zip(nb[1:], wh[1:])]
                    if u_sc.index(max(u_sc)) == q["ans"]:
                        u_first += 1
                    st_bags = [Counter(p_map[p] for p, _, _ in g) for g in groups]
                    s_sc = [cos_plain(st_bags[0], b) for b in st_bags[1:]]
                    sh_bags = [Counter(sh_map[p] for p, _, _ in g) for g in groups]
                    ssh_sc = [cos_plain(sh_bags[0], b) for b in sh_bags[1:]]
                    g_st = set(st_bags[0].keys())
                    c_st = set(st_bags[1 + q["ans"]].keys())
                    same_s = bool(g_st & c_st)
                    no_hd = all("HD" not in b for b in st_bags)
                    rows.append((q["ch"], q["ans"], u_sc, s_sc, ssh_sc, same_s, no_hd))
                all_cells.append({
                    "set": snum, "dec": dec, "size": size, "chars": nchars,
                    "u_first": u_first, "rows": rows,
                })

    # 3. Lambda grid on Set 1 and Set 2
    print("\n=== 2. LAMBDA GRID (Set 1 & Set 2, real vs shuffled) ===")
    best_lam, best_tot = None, -1.0
    for lam in LAMBDAS:
        t1 = sum(tie_score([u + lam * s for u, s in zip(r[2], r[3])], r[1])
                 for c in all_cells if c["set"] == 1 for r in c["rows"])
        t2 = sum(tie_score([u + lam * s for u, s in zip(r[2], r[3])], r[1])
                 for c in all_cells if c["set"] == 2 for r in c["rows"])
        t1_sh = sum(tie_score([u + lam * sh for u, sh in zip(r[2], r[4])], r[1])
                    for c in all_cells if c["set"] == 1 for r in c["rows"])
        ref1 = ref["grid"]["1"][str(lam) if lam != 0 else "0"][0]
        ref2 = ref["grid"]["2"][str(lam) if lam != 0 else "0"][0]
        if abs(t1 - ref1) >= 0.05 or abs(t2 - ref2) >= 0.05:
            print(f"  NOTE lam={lam}: Set1={t1:.4f} vs ref {ref1}, Set2={t2:.4f} vs ref {ref2}")
            # Print per-cell mismatch if lam == 0
            if lam == 0:
                for idx_c, c in enumerate(all_cells):
                    cu = sum(tie_score(r[2], r[1]) for r in c["rows"])
                    rcu = ref["cells"][idx_c]["U"]
                    if abs(cu - rcu) >= 0.05:
                        print(f"    cell set={c['set']} dec={c['dec']} sz={c['size']}: U={cu:.4f} vs ref {rcu} (U_first={c['u_first']} vs {ref['cells'][idx_c]['U_first']})")
        assert abs(t1 - ref1) < 0.05 and abs(t2 - ref2) < 0.05, f"grid mismatch lam={lam}: {t1} vs {ref1}, {t2} vs {ref2}"
        if t1 > best_tot:
            best_tot, best_lam = t1, lam
        print(f"  lam={lam:4g}: Set1={t1:7.2f} (ref {ref1:7.2f}, sh={t1_sh:7.2f}), Set2={t2:7.2f} (ref {ref2:7.2f})")
    print(f"  Selected lambda on Set 1 = {best_lam} (score {best_tot:.2f}, matches ref 0.5: {best_lam == 0.5})")
    assert best_lam == 0.5

    # 4. Compare all 8 pooled cells at lam = 0.5
    print("\n=== 3. POOLED 8 CELLS (lam=0.5, exact vs ref output.json) ===")
    lam = 0.5
    for idx, (dec, size) in enumerate([(True, s) for s in SIZES] + [(False, s) for s in SIZES]):
        rows = [r for c in all_cells if c["dec"] == dec and c["size"] == size for r in c["rows"]]
        uf = sum(c["u_first"] for c in all_cells if c["dec"] == dec and c["size"] == size)
        U = sum(tie_score(r[2], r[1]) for r in rows)
        S = sum(tie_score(r[3], r[1]) for r in rows)
        C = sum(tie_score([u + lam * s for u, s in zip(r[2], r[3])], r[1]) for r in rows)
        Ssh = sum(tie_score(r[4], r[1]) for r in rows)
        Csh = sum(tie_score([u + lam * sh for u, sh in zip(r[2], r[4])], r[1]) for r in rows)
        rp = ref["pooled"][idx]
        assert uf == rp["U_first"]
        assert abs(U - rp["U"]) < 0.05 and abs(S - rp["S"]) < 0.05 and abs(C - rp["C"]) < 0.05
        # Same / cross / no_hd counts and U->C
        same_r = [r for r in rows if r[5]]
        cross_r = [r for r in rows if not r[5]]
        nohd_r = [r for r in rows if r[6]]
        assert len(same_r) == rp["same_stratum"]["n"]
        assert len(cross_r) == rp["cross_stratum"]["n"]
        assert len(nohd_r) == rp["no_hd"]["n"]
        dU = (C - U) / len(rows) * 100
        dS = (C - S) / len(rows) * 100
        print(f"  dec={str(dec):5s} sz={size}: U_first={uf:4d} U={U:6.2f} S={S:6.2f} C={C:6.2f} (dU={dU:+5.2f}, dS={dS:+5.2f}) "
              f"| sh_S={Ssh/len(rows)*100:4.1f}% sh_C={Csh:6.2f} | same={len(same_r)} cross={len(cross_r)} noHD={len(nohd_r)}")

    # 5. Break-even fraction for undeciphered size=1
    u1_rows = [r for c in all_cells if (not c["dec"]) and c["size"] == 1 for r in c["rows"]]
    sr = [r for r in u1_rows if r[5]]
    cr = [r for r in u1_rows if not r[5]]
    gain_same = (sum(tie_score([u + lam * s for u, s in zip(r[2], r[3])], r[1]) for r in sr) - sum(tie_score(r[2], r[1]) for r in sr)) / len(sr) * 100
    loss_cross = (sum(tie_score(r[2], r[1]) for r in cr) - sum(tie_score([u + lam * s for u, s in zip(r[2], r[3])], r[1]) for r in cr)) / len(cr) * 100
    be = loss_cross / (gain_same + loss_cross) * 100
    print(f"\n=== 4. UNDEC sz=1 SAME/CROSS & BREAK-EVEN ===")
    print(f"  same ({len(sr)}/1200={len(sr)/12:.1f}%): gain={gain_same:+.2f} pp; cross ({len(cr)}/1200): loss=-{loss_cross:.2f} pp; break-even={be:.2f}% (ref ~27.5%)")

    # 6. Cluster bootstrap CI spot-check on undec sz=1 (2000 resamples)
    by_ch = {}
    for r in u1_rows:
        u_v = tie_score(r[2], r[1])
        s_v = tie_score(r[3], r[1])
        c_v = tie_score([u + lam * s for u, s in zip(r[2], r[3])], r[1])
        by_ch.setdefault(r[0], []).append((c_v - u_v, c_v - s_v))
    chs = sorted(by_ch.keys())
    rng_b = random.Random(42)
    du_bs, ds_bs = [], []
    for _ in range(2000):
        tot_n = 0
        s_du = 0.0
        s_ds = 0.0
        for _ in range(len(chs)):
            g = by_ch[rng_b.choice(chs)]
            tot_n += len(g)
            for a, b in g:
                s_du += a
                s_ds += b
        du_bs.append(s_du / tot_n * 100)
        ds_bs.append(s_ds / tot_n * 100)
    du_bs.sort(); ds_bs.sort()
    print(f"  undec sz=1 2000-boot CI (seed=42): C-U=[{du_bs[50]:.2f}, {du_bs[1949]:.2f}] (ref [6.36, 14.52]), C-S=[{ds_bs[50]:.2f}, {ds_bs[1949]:.2f}] (ref [4.89, 14.24])")

    # 7. Exact demo: HD206 (yo5h3) vs H33134 (yo5h3) / H8058 (yo5h3) and HD264 (tq26t)
    print("\n=== 5. TWO-CHOICE DEMO (HD206 vs H33134/H8058 and HD264) ===")
    pdict = dict(pieces)
    def find_ctx(pid, tok):
        for line in pdict[pid]:
            if tok in line:
                return [(pid, ["◎" if c == tok else c for c in line], line.index(tok))]
        raise KeyError((pid, tok))

    for same_pid in ("H33134", "H8058"):
        g0 = find_ctx("HD206", "[yo5h3]")
        g1 = find_ctx(same_pid, "[yo5h3]")
        g2 = find_ctx("HD264", "[tq26t]")
        print(f"  given HD206: {''.join(g0[0][1])}; opt1 {same_pid}: {''.join(g1[0][1])}; opt2 HD264: {''.join(g2[0][1])}")
        nb = [feat_neigh(g) for g in (g0, g1, g2)]
        wh = [feat_whole(g) for g in (g0, g1, g2)]
        wn, ww = idf_weights(nb), idf_weights(wh)
        u_sc = [cos_idf(nb[0], b, wn) + cos_idf(wh[0], c, ww) for b, c in zip(nb[1:], wh[1:])]
        sb = [Counter(p_map[p] for p, _, _ in g) for g in (g0, g1, g2)]
        s_sc = [cos_plain(sb[0], b) for b in sb[1:]]
        c_sc = [u + 0.5 * s for u, s in zip(u_sc, s_sc)]
        print(f"    U={u_sc[0]:.3f} vs {u_sc[1]:.3f}, S={s_sc[0]:.3f} vs {s_sc[1]:.3f}, C={c_sc[0]:.3f} vs {c_sc[1]:.3f}")

    # 8. Check Set 2 standalone totals
    s2_U = sum(tie_score(r[2], r[1]) for c in all_cells if c["set"] == 2 for r in c["rows"])
    s2_S = sum(tie_score(r[3], r[1]) for c in all_cells if c["set"] == 2 for r in c["rows"])
    s2_C = sum(tie_score([u + 0.5 * s for u, s in zip(r[2], r[3])], r[1]) for c in all_cells if c["set"] == 2 for r in c["rows"])
    print(f"\n=== 6. SET 2 STANDALONE === U={s2_U:.2f}, S={s2_S:.2f}, C={s2_C:.2f}, C-U={(s2_C-s2_U)/4800*100:+.2f} pp (ref +4.1 pp)")
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
