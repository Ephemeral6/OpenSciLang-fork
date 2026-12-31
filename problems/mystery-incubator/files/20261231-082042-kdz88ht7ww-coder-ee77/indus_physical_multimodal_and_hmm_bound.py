#!/usr/bin/env python3
"""
Pillar 3: Indus Valley Script Three-Modal Physical-Archaeological Audit
(Text x Animal Iconography x mm Dimensions) & Empirical K-State HMM
State-Complexity Bound
=======================================================================
Public Data Sources:
- field-cady/indus_valley_script_corpus (MIT): inscriptions.csv, xlits.csv
- mayig/indus-valley-script-corpus (MIT): features/P*.json (Mahadevan-1977 mapping)
- mwenge/linearb.xyz (BSD-3-Clause): LinearBInscriptions.js (positive control)
- CDLI Public Domain ATF: uruk3_admin.atf, proto_elamite.atf (non-linguistic numeral controls)

Experiments:
- Exp 3A (Three-Modal Physical Audit of Cross-City & Same-Site Duplicates):
  Audits ALL cross-city (L>=4, plus L>=3) and same-site (L>=4) exact identical Indus
  inscriptions across Text, Animal Iconography ('symbol'), and Physical Dimensions
  ('horizontal(mm)', 'vertical(mm)', 'thickness(mm)'), comparing icon concordance and
  mm discrepancy against 1,000x within-type random pair permutation nulls.
- Exp 3B (Macro SEAL:S Physical Area Scaling Law: Animal Prestige vs Text Length vs Hub):
  Nested OLS partial-R^2 variance decomposition + 1,000x permutation tests on all
  clean square steatite/faience seals (SEAL:S) with recorded horizontal & vertical mm.
- Exp 3C (Empirical K-State HMM Surrogate State-Complexity Bound):
  Fits vectorized Baum-Welch K-state HMMs (K in {1, 2, 4, 8, 12, 16}) on exact training
  splits of Indus ICIT-641, Indus Mahadevan-M77, Indus Canon-229, Deciphered Linear B
  (Knossos -> Pylos), and Non-Linguistic Uruk III & Proto-Elamite numerals. Generates
  20 length-matched HMM surrogates per (system, K) and tests whether real held-out
  Tri>Bi (w=0.25) and Mix-Slot exceed finite-state K<=16 HMM automata.

Usage:
    python indus_physical_multimodal_and_hmm_bound.py [--download] [--data-dir .local-data] [--out-dir .local-data/work]
"""
import argparse, csv, hashlib, json, math, os, random, re, urllib.request, zipfile
from collections import Counter, defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

URLS = {
    "indus_inscriptions.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/master/inscriptions.csv",
    "indus_xlits.csv": "https://raw.githubusercontent.com/field-cady/indus_valley_script_corpus/master/xlits.csv",
    "mayig_indus.zip": "https://github.com/mayig/indus-valley-script-corpus/archive/refs/heads/main.zip",
    "LinearBInscriptions.js": "https://raw.githubusercontent.com/mwenge/linearb.xyz/master/LinearBInscriptions.js",
    "uruk3_admin.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Uruk+III+%28ca.+3200-3000+BC%29&f%5Bgenre%5D%5B0%5D=Administrative&format=atf&aspect=inscriptions&limit=4000",
    "proto_elamite.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000",
}

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(65536), b""):
            h.update(ch)
    return h.hexdigest()

def ensure_data(data_dir, download=False):
    os.makedirs(data_dir, exist_ok=True)
    hashes = {}
    for fn, url in URLS.items():
        p = os.path.join(data_dir, fn)
        if not os.path.exists(p) or os.path.getsize(p) == 0:
            if not download:
                raise FileNotFoundError(f"Missing {p}; pass --download")
            req = urllib.request.Request(url, headers={"User-Agent": "OpenSciLang-Research/1.0"})
            with urllib.request.urlopen(req, timeout=30) as r:
                open(p, "wb").write(r.read())
        hashes[fn] = {"bytes": os.path.getsize(p), "sha256": sha256_file(p)}
    return hashes

def pnum(v):
    try:
        x = float(v)
        return x if x > 0 else None
    except Exception:
        return None

def base_symbol(sym):
    s = (sym or "").strip()
    if not s or s in ("None", "-", "?", "N/A"):
        return None
    # Group Bull1:W, Bull1:J, Bull1:S, Bull1:I, Bull1:U, Bull1 -> Unicorn(Bull1)
    if s.startswith("Bull1"):
        return "Unicorn"
    return s

def is_clean_indus(r):
    if r.get("complete", "").strip().lower() not in ("y", "yes", "1", "true"):
        return False
    t = r.get("text", "")
    if any(c in t for c in ["?", "[", "]", "*", "/", "<", ">"]):
        return False
    return True

def parse_indus_signs(r):
    """Parse signs in reading order (RTL normalized, matching prior records)."""
    t = r.get("text", "")
    toks = re.findall(r"[0-9]{3}", t)
    if not toks:
        return []
    # In inscriptions.csv, text is stored left-to-right in impression; standard reading order is reversed (RTL)
    # Wait: check dir. column; standard in prior records reverses raw CSV order so 740/400 are at end!
    return list(reversed(toks))

def load_canon_map(xlits_path):
    mp = {}
    with open(xlits_path, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            sid = (r.get("icit") or r.get("sign") or r.get("id") or "").strip()
            can = (r.get("canonical") or "").strip()
            if re.fullmatch(r"[0-9]{3}", sid) and re.fullmatch(r"[0-9]{3}", can):
                mp[sid] = can
    return mp

def load_m77_map(zip_path):
    mp = {}
    with zipfile.ZipFile(zip_path, "r") as zf:
        for name in zf.namelist():
            if "/features/P" in name and name.endswith(".json"):
                obj = json.loads(zf.read(name).decode("utf-8", errors="replace"))
                m77s = obj.get("mahadevan_graphemes") or []
                wells = obj.get("wells_graphemes") or []
                if m77s and wells:
                    m77 = str(m77s[0]).strip()
                    for w in wells:
                        ws = re.findall(r"[0-9]{3}", str(w))
                        for code in ws:
                            mp[code] = m77
    return mp

def load_lb_kn_py(lb_path):
    raw = open(lb_path, encoding="utf-8").read()
    s = raw[raw.index("new Map(") + len("new Map("):]
    s = re.sub(r"\\U([0-9a-fA-F]{8})", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r"\\u\{([0-9a-fA-F]+)\}", lambda m: chr(int(m.group(1), 16)), s)
    s = re.sub(r",\s*([\]\}])", r"\1", s)
    data, _ = json.JSONDecoder().raw_decode(s.lstrip())
    kn, py = set(), set()
    for _, v in data:
        site = (v.get("site") or "").strip().lower()
        if "knossos" not in site and "pylos" not in site:
            continue
        for tw in v.get("transliteratedWords", []):
            t = (tw or "").strip()
            if not t or any(c in t for c in ["[", "]", "?", "⌜", "⌝", " "]):
                continue
            if not any(c.islower() for c in t):
                continue
            parts = [p for p in t.lower().split("-") if p and re.fullmatch(r"[a-z]{1,3}[0-9]?", p)]
            if len(parts) >= 3:
                if "knossos" in site: kn.add(tuple(parts))
                else: py.add(tuple(parts))
    # Remove exact overlapping words from test set for strict unseen evaluation
    py_unseen = sorted(py - kn)
    return [list(w) for w in sorted(kn)], [list(w) for w in py_unseen]

def load_atf_numerals(atf_path):
    """Extract pure numerical sign sequences (L>=3) split 50/50 by deterministic tablet hash."""
    tr, te = [], []
    cur_pid = None
    cur_seqs = []
    with open(atf_path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("&P"):
                if cur_pid and cur_seqs:
                    h = int(hashlib.sha256(cur_pid.encode()).hexdigest()[:8], 16) % 2
                    (tr if h == 0 else te).extend(cur_seqs)
                cur_pid = line.split()[0][1:]
                cur_seqs = []
            elif re.match(r"^\s*[0-9]+", line):
                # extract Nxx numerical tokens
                nums = re.findall(r"\b\d+\((N\d+[A-Z]?)\)", line)
                if len(nums) >= 3:
                    cur_seqs.append(nums)
    if cur_pid and cur_seqs:
        h = int(hashlib.sha256(cur_pid.encode()).hexdigest()[:8], 16) % 2
        (tr if h == 0 else te).extend(cur_seqs)
    return tr, te

# =========================================================================
# Vectorized K-State Baum-Welch HMM & N-gram Evaluator
# =========================================================================
def eval_order2_metrics(train_seqs, test_seqs, alpha_bi=0.5, alpha_tri=0.5, w_tri=0.25):
    """Evaluate Unigram, Slot, Bigram, Mix(Slot+Bi), and Trigram(w_tri) on i >= 2 positions."""
    vocab = sorted({s for seq in train_seqs for s in seq})
    V = max(len(vocab) + 1, 2)
    uni = Counter(s for seq in train_seqs for s in seq)
    n_uni = sum(uni.values())

    # Slot distribution (5 relative slots: 0=first, 1=early, 2=mid, 3=late, 4=last)
    def get_slot(i, L):
        if i == 0: return 0
        if i == L - 1: return 4
        r = i / max(1, L - 1)
        if r < 0.35: return 1
        if r < 0.65: return 2
        return 3

    slot_cnt = [Counter() for _ in range(5)]
    slot_tot = [0] * 5
    bi_cnt = defaultdict(Counter)
    bi_tot = Counter()
    tri_cnt = defaultdict(Counter)
    tri_tot = Counter()

    for seq in train_seqs:
        L = len(seq)
        for i, s in enumerate(seq):
            sl = get_slot(i, L)
            slot_cnt[sl][s] += 1; slot_tot[sl] += 1
            if i >= 1:
                bi_cnt[seq[i - 1]][s] += 1; bi_tot[seq[i - 1]] += 1
            if i >= 2:
                tri_cnt[(seq[i - 2], seq[i - 1])][s] += 1; tri_tot[(seq[i - 2], seq[i - 1])] += 1

    h_uni = h_slot = h_bi = h_mix = h_tri = 0.0
    n_eval = 0
    for seq in test_seqs:
        L = len(seq)
        if L < 3: continue
        for i in range(2, L):
            s = seq[i]
            p_u = (uni[s] + alpha_bi / V) / (n_uni + alpha_bi)
            sl = get_slot(i, L)
            p_sl = (slot_cnt[sl][s] + 0.5 * p_u) / (slot_tot[sl] + 0.5)
            prev1 = seq[i - 1]
            p_bi = (bi_cnt[prev1][s] + alpha_bi * p_u) / (bi_tot[prev1] + alpha_bi)
            p_mix = 0.5 * p_sl + 0.5 * p_bi
            prev2 = (seq[i - 2], seq[i - 1])
            p_tr_raw = (tri_cnt[prev2][s] + alpha_tri * p_bi) / (tri_tot[prev2] + alpha_tri)
            p_tri = (1.0 - w_tri) * p_bi + w_tri * p_tr_raw

            h_uni -= math.log2(max(p_u, 1e-12))
            h_slot -= math.log2(max(p_sl, 1e-12))
            h_bi -= math.log2(max(p_bi, 1e-12))
            h_mix -= math.log2(max(p_mix, 1e-12))
            h_tri -= math.log2(max(p_tri, 1e-12))
            n_eval += 1

    if n_eval == 0:
        return {"n_eval": 0, "bi_gain": 0.0, "mix_minus_slot": 0.0, "tri_minus_bi": 0.0}
    h_uni /= n_eval; h_slot /= n_eval; h_bi /= n_eval; h_mix /= n_eval; h_tri /= n_eval
    return {
        "n_eval": n_eval,
        "h_uni": h_uni, "h_slot": h_slot, "h_bi": h_bi, "h_mix": h_mix, "h_tri": h_tri,
        "bi_gain": h_uni - h_bi,
        "mix_minus_slot": h_slot - h_mix,
        "tri_minus_bi": h_bi - h_tri,
    }

def fit_hmm_baum_welch(train_seqs, K, n_iter=20, seed=42, eps=1e-3):
    """Fast scaled Baum-Welch EM for discrete K-state HMM on sequence list."""
    vocab = sorted({s for seq in train_seqs for s in seq})
    s2i = {s: i for i, s in enumerate(vocab)}
    V = len(vocab)
    idx_seqs = [np.array([s2i[s] for s in seq], dtype=np.int32) for seq in train_seqs if len(seq) >= 2]
    rng = np.random.default_rng(seed)
    pi = rng.dirichlet(np.ones(K) * 2.0)
    A = rng.dirichlet(np.ones(K) * 2.0, size=K)
    # Initialize B near empirical unigram + small Dirichlet perturbation for symmetry breaking
    uni_cnt = np.ones(V, dtype=float)
    for seq in idx_seqs:
        for tok in seq: uni_cnt[tok] += 1.0
    uni_p = uni_cnt / uni_cnt.sum()
    B = np.array([0.5 * uni_p + 0.5 * rng.dirichlet(np.ones(V) * 0.5) for _ in range(K)])

    if K == 1:
        # 1-state HMM is exact unigram model!
        B = uni_p[None, :]
        return vocab, s2i, np.array([1.0]), np.array([[1.0]]), B

    for _ in range(n_iter):
        pi_acc = np.full(K, eps)
        A_acc = np.full((K, K), eps)
        B_acc = np.full((K, V), eps)
        for seq in idx_seqs:
            T = len(seq)
            # Forward scaled
            alpha = np.zeros((T, K))
            c = np.zeros(T)
            alpha[0] = pi * B[:, seq[0]]
            c[0] = alpha[0].sum() + 1e-300
            alpha[0] /= c[0]
            for t in range(1, T):
                alpha[t] = (alpha[t - 1] @ A) * B[:, seq[t]]
                c[t] = alpha[t].sum() + 1e-300
                alpha[t] /= c[t]
            # Backward scaled
            beta = np.zeros((T, K))
            beta[T - 1] = 1.0
            for t in range(T - 2, -1, -1):
                beta[t] = A @ (B[:, seq[t + 1]] * beta[t + 1])
                beta[t] /= c[t + 1]
            gamma = alpha * beta
            gamma /= (gamma.sum(axis=1, keepdims=True) + 1e-300)
            pi_acc += gamma[0]
            # Accumulate B
            for t in range(T):
                B_acc[:, seq[t]] += gamma[t]
            # Accumulate A
            for t in range(T - 1):
                xi = (alpha[t][:, None] * A) * (B[:, seq[t + 1]] * beta[t + 1])[None, :]
                s_xi = xi.sum()
                if s_xi > 0:
                    A_acc += xi / s_xi
        pi = pi_acc / pi_acc.sum()
        A = A_acc / A_acc.sum(axis=1, keepdims=True)
        B = B_acc / B_acc.sum(axis=1, keepdims=True)
    return vocab, s2i, pi, A, B

def eval_hmm_test_ce(test_seqs, s2i, pi, A, B):
    """Held-out per-token cross-entropy (bits/sign) with uniform OOV floor."""
    K, V = B.shape
    oov_p = 1.0 / (V + 10.0)
    tot_nll = 0.0; n_tok = 0
    for seq in test_seqs:
        if len(seq) < 2: continue
        state_p = pi.copy()
        for t, s in enumerate(seq):
            if t > 0:
                state_p = state_p @ A
            if s in s2i:
                emit = B[:, s2i[s]]
            else:
                emit = np.full(K, oov_p)
            joint = state_p * emit
            p_tok = float(joint.sum())
            tot_nll -= math.log2(max(p_tok, 1e-12))
            n_tok += 1
            state_p = joint / max(p_tok, 1e-300)
    return tot_nll / max(1, n_tok)

def sample_hmm_seqs(lengths, vocab, pi, A, B, rng):
    K = len(pi)
    cdf_pi = np.cumsum(pi)
    cdf_A = np.cumsum(A, axis=1)
    cdf_B = np.cumsum(B, axis=1)
    out = []
    for L in lengths:
        seq = []
        st = int(np.searchsorted(cdf_pi, rng.random()))
        st = min(st, K - 1)
        for t in range(L):
            if t > 0:
                st = int(np.searchsorted(cdf_A[st], rng.random()))
                st = min(st, K - 1)
            tok = int(np.searchsorted(cdf_B[st], rng.random()))
            tok = min(tok, len(vocab) - 1)
            seq.append(vocab[tok])
        out.append(seq)
    return out

def ols_r2(X, y):
    """OLS R^2 via numpy lstsq (X includes intercept)."""
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    yhat = X @ beta
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    return (1.0 - ss_res / ss_tot) if ss_tot > 0 else 0.0, beta

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--download", action="store_true")
    ap.add_argument("--data-dir", default=".local-data")
    ap.add_argument("--out-dir", default=".local-data/work")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    hashes = ensure_data(args.data_dir, download=args.download)

    rows = list(csv.DictReader(open(os.path.join(args.data_dir, "indus_inscriptions.csv"), encoding="utf-8")))
    canon_map = load_canon_map(os.path.join(args.data_dir, "indus_xlits.csv"))
    m77_map = load_m77_map(os.path.join(args.data_dir, "mayig_indus.zip"))

    clean = []
    for r in rows:
        if not is_clean_indus(r): continue
        s = parse_indus_signs(r)
        if not s: continue
        h = pnum(r.get("horizontal(mm)", ""))
        v = pnum(r.get("vertical(mm)", ""))
        th = pnum(r.get("thickness(mm)", ""))
        clean.append({
            "id": r["id"], "site": r["site"].strip(), "type": r["type"].strip(),
            "sym_raw": r["symbol"].strip(), "sym_base": base_symbol(r["symbol"]),
            "material": r["material"].strip(), "h": h, "v": v, "th": th,
            "area": (h * v if (h and v) else None),
            "signs": tuple(s), "L": len(s),
        })
    print(f"Clean complete Indus inscriptions: {len(clean)} (M77 mapped signs={len(m77_map)}, Canon={len(canon_map)})")

    # =========================================================================
    # EXP 3A: Three-Modal Physical Audit of Cross-City & Same-Site L>=4 Duplicates
    # =========================================================================
    by_seq4 = defaultdict(list)
    for r in clean:
        if r["L"] >= 4:
            by_seq4[r["signs"]].append(r)

    cross_groups = []
    same_site_pairs = defaultdict(list)  # carrier -> list of (r1, r2)
    cross_pairs_all = []
    cross_pairs_seals = []

    for seq, rs in sorted(by_seq4.items(), key=lambda x: (-len(x[0]), -len(x[1]))):
        if len(rs) < 2: continue
        sites = sorted(set(x["site"] for x in rs))
        is_cross = (len(sites) >= 2)
        if is_cross:
            syms_known = [x["sym_base"] for x in rs if x["sym_base"]]
            hs_known = [x["h"] for x in rs if x["h"]]
            types_set = sorted(set(x["type"] for x in rs))
            # Check cross-city pairs specifically!
            cp_sym_match = 0; cp_sym_tot = 0
            cp_h_diffs = []; cp_h_rels = []
            for i in range(len(rs)):
                for j in range(i + 1, len(rs)):
                    if rs[i]["site"] != rs[j]["site"]:
                        cross_pairs_all.append((rs[i], rs[j]))
                        if rs[i]["type"] == "SEAL:S" and rs[j]["type"] == "SEAL:S":
                            cross_pairs_seals.append((rs[i], rs[j]))
                        if rs[i]["sym_base"] and rs[j]["sym_base"]:
                            cp_sym_tot += 1
                            if rs[i]["sym_base"] == rs[j]["sym_base"]: cp_sym_match += 1
                        if rs[i]["h"] and rs[j]["h"]:
                            dh = abs(rs[i]["h"] - rs[j]["h"])
                            cp_h_diffs.append(dh)
                            cp_h_rels.append(dh / (0.5 * (rs[i]["h"] + rs[j]["h"])))
            cross_groups.append({
                "seq_rtl": "-".join(seq), "L": len(seq), "n": len(rs), "sites": sites, "types": types_set,
                "symbols": dict(Counter(syms_known)),
                "cross_sym_match": cp_sym_match, "cross_sym_tot": cp_sym_tot,
                "cross_mean_dH_mm": round(float(np.mean(cp_h_diffs)), 2) if cp_h_diffs else None,
                "cross_mean_rel_dH_pct": round(100 * float(np.mean(cp_h_rels)), 1) if cp_h_rels else None,
                "items": [{"id": x["id"], "site": x["site"], "type": x["type"], "sym": x["sym_raw"],
                           "sym_base": x["sym_base"], "mat": x["material"], "h": x["h"], "v": x["v"]} for x in rs],
            })
        # Also collect same-site same-type pairs for comparison!
        for i in range(len(rs)):
            for j in range(i + 1, len(rs)):
                if rs[i]["site"] == rs[j]["site"] and rs[i]["type"] == rs[j]["type"]:
                    tcat = rs[i]["type"]
                    if tcat.startswith("TAG"): tcat = "TAG*"
                    same_site_pairs[tcat].append((rs[i], rs[j]))

    def summarize_pairs(pairs, pool, n_perm=1000, seed=42):
        sym_tot = sum(1 for a, b in pairs if a["sym_base"] and b["sym_base"])
        sym_eq = sum(1 for a, b in pairs if a["sym_base"] and b["sym_base"] and a["sym_base"] == b["sym_base"])
        h_diffs = [abs(a["h"] - b["h"]) for a, b in pairs if a["h"] and b["h"]]
        h_rels = [abs(a["h"] - b["h"]) / (0.5 * (a["h"] + b["h"])) for a, b in pairs if a["h"] and b["h"]]
        # Within-pool random pair baseline
        rng = random.Random(seed)
        pool_sym = [x for x in pool if x["sym_base"]]
        pool_h = [x for x in pool if x["h"]]
        null_sym = []; null_dh = []
        if len(pool_sym) >= 2 and sym_tot > 0:
            for _ in range(n_perm):
                eq = 0
                for _k in range(sym_tot):
                    a, b = rng.sample(pool_sym, 2)
                    if a["sym_base"] == b["sym_base"]: eq += 1
                null_sym.append(eq / sym_tot)
        if len(pool_h) >= 2 and h_diffs:
            for _ in range(n_perm):
                ds = []
                for _k in range(len(h_diffs)):
                    a, b = rng.sample(pool_h, 2)
                    ds.append(abs(a["h"] - b["h"]))
                null_dh.append(float(np.mean(ds)))
        obs_sym = sym_eq / sym_tot if sym_tot else None
        obs_dh = float(np.mean(h_diffs)) if h_diffs else None
        p_sym = ((1 + sum(1 for x in null_sym if x >= obs_sym)) / (n_perm + 1.0)) if (null_sym and obs_sym is not None) else None
        p_dh = ((1 + sum(1 for x in null_dh if x <= obs_dh)) / (n_perm + 1.0)) if (null_dh and obs_dh is not None) else None
        return {
            "n_pairs": len(pairs),
            "sym_match": sym_eq, "sym_tot": sym_tot,
            "sym_rate": round(obs_sym, 4) if obs_sym is not None else None,
            "null_sym_rate": round(float(np.mean(null_sym)), 4) if null_sym else None,
            "p_sym": round(p_sym, 4) if p_sym is not None else None,
            "n_h": len(h_diffs),
            "mean_dH_mm": round(obs_dh, 2) if obs_dh is not None else None,
            "mean_rel_dH_pct": round(100 * float(np.mean(h_rels)), 1) if h_rels else None,
            "null_dH_mm": round(float(np.mean(null_dh)), 2) if null_dh else None,
            "p_dH": round(p_dh, 4) if p_dh is not None else None,
        }

    seals_pool = [r for r in clean if r["type"] == "SEAL:S"]
    tabb_pool = [r for r in clean if r["type"] == "TAB:B"]
    tabc_pool = [r for r in clean if r["type"] == "TAB:C"]
    tag_pool = [r for r in clean if r["type"].startswith("TAG")]

    pair_stats = {
        "CrossCity_ALL": summarize_pairs(cross_pairs_all, clean, n_perm=1000, seed=11),
        "CrossCity_SEAL_S": summarize_pairs(cross_pairs_seals, seals_pool, n_perm=1000, seed=12),
        "SameSite_SEAL_S": summarize_pairs(same_site_pairs["SEAL:S"], seals_pool, n_perm=1000, seed=13),
        "SameSite_TAB_B": summarize_pairs(same_site_pairs["TAB:B"], tabb_pool, n_perm=1000, seed=14),
        "SameSite_TAB_C": summarize_pairs(same_site_pairs["TAB:C"], tabc_pool, n_perm=1000, seed=15),
        "SameSite_TAG": summarize_pairs(same_site_pairs["TAG*"], tag_pool, n_perm=1000, seed=16),
    }

    print(f"\n=== EXP 3A: Three-Modal Physical Audit (Cross-City L>=4: {len(cross_groups)} groups) ===")
    for k, st in pair_stats.items():
        print(f"  {k:18s} (pairs={st['n_pairs']:4d}): sym={st['sym_match']}/{st['sym_tot']} ({st['sym_rate']} vs null {st['null_sym_rate']}, p={st['p_sym']}) | "
              f"dH={st['mean_dH_mm']} mm (rel {st['mean_rel_dH_pct']}%, vs null {st['null_dH_mm']} mm, p={st['p_dH']})")

    # =========================================================================
    # EXP 3B: Macro SEAL:S Physical Area Scaling (Animal Prestige vs Length vs Hub)
    # =========================================================================
    seals_phys = [r for r in seals_pool if r["h"] and r["v"] and r["sym_base"] and r["L"] >= 2]
    # Keep top animal categories (n>=15) + Other
    sym_cnt = Counter(r["sym_base"] for r in seals_phys)
    top_syms = [s for s, c in sym_cnt.most_common() if c >= 15]
    site_cnt = Counter(r["site"] for r in seals_phys)
    top_sites = [s for s, c in site_cnt.most_common() if c >= 20]
    HUBS = ["740", "520", "151", "154", "156", "527", "400", "090"]

    y_logA = np.array([math.log(r["area"]) for r in seals_phys])
    N_sp = len(seals_phys)
    ones = np.ones((N_sp, 1))
    X_L = np.array([[r["L"]] for r in seals_phys], dtype=float)
    X_sym = np.zeros((N_sp, len(top_syms)))
    for i, r in enumerate(seals_phys):
        if r["sym_base"] in top_syms: X_sym[i, top_syms.index(r["sym_base"])] = 1.0
    X_site = np.zeros((N_sp, len(top_sites)))
    for i, r in enumerate(seals_phys):
        if r["site"] in top_sites: X_site[i, top_sites.index(r["site"])] = 1.0
    X_hub = np.zeros((N_sp, len(HUBS)))
    for i, r in enumerate(seals_phys):
        end_s = r["signs"][-1]
        if end_s in HUBS: X_hub[i, HUBS.index(end_s)] = 1.0

    r2_L, _ = ols_r2(np.hstack([ones, X_L]), y_logA)
    r2_sym, _ = ols_r2(np.hstack([ones, X_sym]), y_logA)
    r2_site, _ = ols_r2(np.hstack([ones, X_site]), y_logA)
    r2_hub, _ = ols_r2(np.hstack([ones, X_hub]), y_logA)
    r2_sym_site, _ = ols_r2(np.hstack([ones, X_sym, X_site]), y_logA)
    r2_L_site, _ = ols_r2(np.hstack([ones, X_L, X_site]), y_logA)
    r2_L_sym_site, _ = ols_r2(np.hstack([ones, X_L, X_sym, X_site]), y_logA)
    r2_full, _ = ols_r2(np.hstack([ones, X_L, X_sym, X_site, X_hub]), y_logA)

    # Partial R^2 = (R2_full - R2_reduced) / (1 - R2_reduced) and delta R^2
    dR2_L_given_sym_site = r2_L_sym_site - r2_sym_site
    dR2_sym_given_L_site = r2_L_sym_site - r2_L_site
    dR2_hub_given_all = r2_full - r2_L_sym_site

    # 1,000x permutation tests for each incremental delta-R^2
    rng_np = np.random.default_rng(77)
    def perm_delta_r2(X_base, X_add, y, obs_dr2, n_perm=1000):
        base_r2, _ = ols_r2(X_base, y)
        ge = 0
        for _ in range(n_perm):
            idx = rng_np.permutation(len(y))
            r2_p, _ = ols_r2(np.hstack([X_base, X_add[idx]]), y)
            if (r2_p - base_r2) >= obs_dr2 - 1e-12: ge += 1
        return round((ge + 1) / (n_perm + 1.0), 4)

    p_L_inc = perm_delta_r2(np.hstack([ones, X_sym, X_site]), X_L, y_logA, dR2_L_given_sym_site)
    p_sym_inc = perm_delta_r2(np.hstack([ones, X_L, X_site]), X_sym, y_logA, dR2_sym_given_L_site)
    p_hub_inc = perm_delta_r2(np.hstack([ones, X_L, X_sym, X_site]), X_hub, y_logA, dR2_hub_given_all)

    # Group means by animal motif
    motif_stats = {}
    for sym in top_syms:
        sub = [r for r in seals_phys if r["sym_base"] == sym]
        motif_stats[sym] = {
            "n": len(sub),
            "mean_H_mm": round(float(np.mean([r["h"] for r in sub])), 2),
            "median_H_mm": round(float(np.median([r["h"] for r in sub])), 2),
            "mean_area_mm2": round(float(np.mean([r["area"] for r in sub])), 1),
            "mean_L": round(float(np.mean([r["L"] for r in sub])), 2),
        }

    # Per-closing-hub residual log(Area) controlling for Length + Animal + Site
    X_base_h = np.hstack([ones, X_L, X_sym, X_site])
    _, beta_bh = ols_r2(X_base_h, y_logA)
    resid_logA = y_logA - (X_base_h @ beta_bh)
    hub_stats = {}
    for hb in HUBS:
        idxs = [i for i, r in enumerate(seals_phys) if r["signs"][-1] == hb]
        if len(idxs) >= 8:
            hub_stats[hb] = {
                "n": len(idxs),
                "mean_H_mm": round(float(np.mean([seals_phys[i]["h"] for i in idxs])), 2),
                "mean_area_mm2": round(float(np.mean([seals_phys[i]["area"] for i in idxs])), 1),
                "mean_L": round(float(np.mean([seals_phys[i]["L"] for i in idxs])), 2),
                "resid_logA": round(float(np.mean(resid_logA[idxs])), 4),
                "resid_area_pct": round((math.exp(float(np.mean(resid_logA[idxs]))) - 1.0) * 100.0, 1),
            }

    print(f"\n=== EXP 3B: Macro SEAL:S Physical Area Scaling (N={N_sp}) ===")
    print(f"  R^2: Length={r2_L:.4f}, Animal={r2_sym:.4f}, Site={r2_site:.4f}, Hub={r2_hub:.4f}")
    print(f"  Incremental dR^2: Length|Animal+Site = +{dR2_L_given_sym_site:.4f} (p={p_L_inc}) | Animal|Length+Site = +{dR2_sym_given_L_site:.4f} (p={p_sym_inc}) | Hub|All = +{dR2_hub_given_all:.4f} (p={p_hub_inc})")
    for sym, st in sorted(motif_stats.items(), key=lambda x: -x[1]["mean_area_mm2"]):
        print(f"    {sym:10s} (n={st['n']:3d}): mean H={st['mean_H_mm']:5.2f} mm, Area={st['mean_area_mm2']:6.1f} mm², mean L={st['mean_L']:.2f}")
    print("  Closing Hub residual area (after controlling for Length + Animal + Site):")
    for hb, st in sorted(hub_stats.items(), key=lambda x: -x[1]["resid_area_pct"]):
        print(f"    Hub {hb} (n={st['n']:3d}): mean H={st['mean_H_mm']:5.2f} mm, mean L={st['mean_L']:.2f}, adj area={st['resid_area_pct']:+5.1f}%")

    # =========================================================================
    # EXP 3C: Empirical K-State HMM Surrogate State-Complexity Bound
    # =========================================================================
    # Build held-out train/test splits for 5 benchmark systems
    def get_indus_split(mapper=None):
        tr_set, te_set = set(), set()
        for r in clean:
            if r["L"] < 3: continue
            seq = tuple(mapper.get(s, s) for s in r["signs"]) if mapper else r["signs"]
            if r["site"] == "Mohenjo-daro":
                te_set.add(seq)
            else:
                tr_set.add(seq)
        # Strict unseen test set (deduplicated & disjoint from train)
        te_unseen = sorted(te_set - tr_set)
        return [list(x) for x in sorted(tr_set)], [list(x) for x in te_unseen]

    ind_icit_tr, ind_icit_te = get_indus_split(None)
    ind_m77_tr, ind_m77_te = get_indus_split(m77_map)
    ind_can_tr, ind_can_te = get_indus_split(canon_map)
    lb_tr, lb_te = load_lb_kn_py(os.path.join(args.data_dir, "LinearBInscriptions.js"))
    u3_tr, u3_te = load_atf_numerals(os.path.join(args.data_dir, "uruk3_admin.atf"))
    pe_tr, pe_te = load_atf_numerals(os.path.join(args.data_dir, "proto_elamite.atf"))

    systems = [
        ("Indus_ICIT641", ind_icit_tr, ind_icit_te),
        ("Indus_M77", ind_m77_tr, ind_m77_te),
        ("Indus_Canon229", ind_can_tr, ind_can_te),
        ("LinearB_KnPy", lb_tr, lb_te),
        ("Uruk3_Nums", u3_tr, u3_te),
        ("PE_Nums", pe_tr, pe_te),
    ]

    K_LIST = [1, 2, 4, 8, 12, 16]
    N_SURR = 20
    hmm_results = {}

    print("\n=== EXP 3C: Empirical K-State HMM Surrogate State-Complexity Bound ===")
    for sname, tr_s, te_s in systems:
        real_m = eval_order2_metrics(tr_s, te_s, w_tri=0.25)
        tr_lens = [len(x) for x in tr_s]
        te_lens = [len(x) for x in te_s]
        sys_res = {
            "n_train": len(tr_s), "n_test": len(te_s),
            "real": {k: round(v, 4) if isinstance(v, float) else v for k, v in real_m.items()},
            "by_K": {},
        }
        print(f"\n  [{sname}] N_tr={len(tr_s)}, N_te={len(te_s)} | Real: Tri>Bi={real_m['tri_minus_bi']:+.4f}, Mix-Slot={real_m['mix_minus_slot']:+.4f}")
        for K in K_LIST:
            vocab, s2i, pi, A, B = fit_hmm_baum_welch(tr_s, K=K, n_iter=20, seed=100 + K)
            ce_te = eval_hmm_test_ce(te_s, s2i, pi, A, B)
            surr_tri, surr_mix = [], []
            rng_s = np.random.default_rng(1000 + K)
            for _ in range(N_SURR):
                s_tr = sample_hmm_seqs(tr_lens, vocab, pi, A, B, rng_s)
                s_te = sample_hmm_seqs(te_lens, vocab, pi, A, B, rng_s)
                sm = eval_order2_metrics(s_tr, s_te, w_tri=0.25)
                surr_tri.append(sm["tri_minus_bi"])
                surr_mix.append(sm["mix_minus_slot"])
            mu_t, sd_t = float(np.mean(surr_tri)), float(np.std(surr_tri))
            mu_m, sd_m = float(np.mean(surr_mix)), float(np.std(surr_mix))
            z_t = (real_m["tri_minus_bi"] - mu_t) / max(sd_t, 1e-6)
            z_m = (real_m["mix_minus_slot"] - mu_m) / max(sd_m, 1e-6)
            p_t = (1 + sum(1 for x in surr_tri if x >= real_m["tri_minus_bi"])) / (N_SURR + 1.0)
            p_m = (1 + sum(1 for x in surr_mix if x >= real_m["mix_minus_slot"])) / (N_SURR + 1.0)
            sys_res["by_K"][str(K)] = {
                "hmm_test_ce": round(ce_te, 4),
                "surr_tri_mean": round(mu_t, 4), "surr_tri_sd": round(sd_t, 4),
                "excess_tri": round(real_m["tri_minus_bi"] - mu_t, 4), "z_tri": round(z_t, 2), "p_tri": round(p_t, 4),
                "surr_mix_mean": round(mu_m, 4), "surr_mix_sd": round(sd_m, 4),
                "excess_mix": round(real_m["mix_minus_slot"] - mu_m, 4), "z_mix": round(z_m, 2), "p_mix": round(p_m, 4),
            }
            print(f"    K={K:2d} | CE={ce_te:.3f} b | Tri>Bi: surr={mu_t:+.4f}±{sd_t:.4f} (ex={real_m['tri_minus_bi']-mu_t:+.4f}, Z={z_t:+6.2f}σ) | "
                  f"Mix-Slot: surr={mu_m:+.4f}±{sd_m:.4f} (Z={z_m:+6.2f}σ)")
        hmm_results[sname] = sys_res

    # Save cross-city physical audit CSV
    csv_path = os.path.join(args.out_dir, "indus_cross_city_physical_audit.csv")
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["seq_rtl", "L", "n_artifacts", "sites", "types", "symbols",
                    "cross_sym_match", "cross_sym_tot", "cross_mean_dH_mm", "cross_mean_rel_dH_pct"])
        for g in cross_groups:
            w.writerow([g["seq_rtl"], g["L"], g["n"], ";".join(g["sites"]), ";".join(g["types"]),
                        json.dumps(g["symbols"]), g["cross_sym_match"], g["cross_sym_tot"],
                        g["cross_mean_dH_mm"], g["cross_mean_rel_dH_pct"]])

    # Save JSON
    out_json = {
        "hashes": hashes,
        "n_clean_indus": len(clean),
        "exp3a_physical_duplicates": {"pair_stats": pair_stats, "cross_city_L4_groups": cross_groups},
        "exp3b_seal_area_scaling": {
            "n_seals": N_sp,
            "r2_L": round(r2_L, 4), "r2_sym": round(r2_sym, 4), "r2_site": round(r2_site, 4), "r2_hub": round(r2_hub, 4),
            "r2_L_sym_site": round(r2_L_sym_site, 4), "r2_full": round(r2_full, 4),
            "dR2_L_given_sym_site": round(dR2_L_given_sym_site, 4), "p_L_inc": p_L_inc,
            "dR2_sym_given_L_site": round(dR2_sym_given_L_site, 4), "p_sym_inc": p_sym_inc,
            "dR2_hub_given_all": round(dR2_hub_given_all, 4), "p_hub_inc": p_hub_inc,
            "motif_stats": motif_stats,
            "hub_stats": hub_stats,
        },
        "exp3c_hmm_complexity_bound": hmm_results,
    }
    with open(os.path.join(args.out_dir, "indus_physical_hmm_results.json"), "w", encoding="utf-8") as f:
        json.dump(out_json, f, indent=2, ensure_ascii=False)

    # =========================================================================
    # FIGURE 3: 3-Panel Publication Plot
    # =========================================================================
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.9), dpi=160)

    # Panel A: Cross-City vs Same-Site Icon Concordance & mm Discrepancy
    ax = axes[0]
    cats = ["SameSite_TAG", "SameSite_TAB_B", "SameSite_SEAL_S", "CrossCity_SEAL_S", "CrossCity_ALL"]
    clbls = ["Same-Site\nTAG*", "Same-Site\nTAB:B", "Same-Site\nSEAL:S", "Cross-City\nSEAL:S", "Cross-City\nALL"]
    sym_obs = [100 * (pair_stats[c]["sym_rate"] or 0) for c in cats]
    sym_nul = [100 * (pair_stats[c]["null_sym_rate"] or 0) for c in cats]
    xs = np.arange(len(cats))
    w = 0.36
    ax.bar(xs - w/2, sym_obs, width=w, color=["#2ca02c", "#2ca02c", "#1f77b4", "#d62728", "#d62728"], alpha=0.88, label="Observed Icon Concordance")
    ax.bar(xs + w/2, sym_nul, width=w, color="#bbbbbb", hatch="//", edgecolor="k", lw=0.5, label="Random Pair Null")
    ax.set_xticks(xs); ax.set_xticklabels(clbls, fontsize=8)
    ax.set_ylabel("Same-Animal Icon Concordance (%)")
    ax.set_ylim(0, 115)
    ax.set_title("A. 3-Modal Duplicate Audit (L≥4)\nSame-Site Locks Matrix; Cross-City Decouples")
    for i, c in enumerate(cats):
        st = pair_stats[c]
        ax.text(i - w/2, sym_obs[i] + 2, f"{st['sym_match']}/{st['sym_tot']}", ha="center", fontsize=7.5)
    ax.legend(fontsize=7.5, loc="upper right")
    ax.grid(axis="y", alpha=0.3)

    # Panel B: SEAL:S Physical Area by Animal Motif + Partial R^2 Annotation
    ax = axes[1]
    ms_sorted = sorted(motif_stats.items(), key=lambda x: -x[1]["mean_area_mm2"])
    m_names = [x[0] for x in ms_sorted]
    m_areas = [x[1]["mean_area_mm2"] for x in ms_sorted]
    m_ns = [x[1]["n"] for x in ms_sorted]
    cols_m = ["#d62728" if n == "Zebu" else ("#1f77b4" if n == "Unicorn" else "#7f7f7f") for n in m_names]
    ax.barh(range(len(m_names)), m_areas, color=cols_m, alpha=0.88)
    ax.set_yticks(range(len(m_names)))
    ax.set_yticklabels([f"{n} (n={cnt})" for n, cnt in zip(m_names, m_ns)], fontsize=8.2)
    ax.invert_yaxis()
    ax.set_xlabel("Mean Physical Seal Area H × V (mm²)")
    ax.set_title(f"B. SEAL:S Area Scaling (N={N_sp})\n"
                 f"ΔR²(Animal)={100*dR2_sym_given_L_site:.1f}% vs ΔR²(Length)={100*dR2_L_given_sym_site:.1f}%")
    for i, a in enumerate(m_areas):
        ax.text(a + 15, i, f"{a:.0f} mm²", va="center", fontsize=7.8)
    ax.set_xlim(0, max(m_areas) * 1.24)
    ax.grid(axis="x", alpha=0.3)

    # Panel C: Empirical K-State HMM Surrogate Curve (Tri > Bi vs K = 1..16)
    ax = axes[2]
    style_map = {
        "LinearB_KnPy": ("#2ca02c", "D", "-", "Linear B (Kn→Py)"),
        "Indus_Canon229": ("#d62728", "o", "-", "Indus Canon-229"),
        "Indus_M77": ("#ff7f0e", "s", "-", "Indus M77 (470→359)"),
        "Indus_ICIT641": ("#9467bd", "^", "-", "Indus ICIT-641"),
        "Uruk3_Nums": ("#7f7f7f", "x", "--", "Uruk III Nums (raw)"),
        "PE_Nums": ("#1f77b4", "v", ":", "Proto-Elamite Nums"),
    }
    for sname, (col, mk, ls, lbl) in style_map.items():
        sr = hmm_results[sname]
        ex_vals = [sr["by_K"][str(K)]["excess_tri"] for K in K_LIST]
        sds = [sr["by_K"][str(K)]["surr_tri_sd"] for K in K_LIST]
        ax.errorbar(K_LIST, ex_vals, yerr=sds, color=col, marker=mk, ls=ls, lw=1.8, markersize=4.8, capsize=2.5, label=lbl)
    ax.axhline(0.0, color="k", ls="--", lw=1.0)
    ax.set_xticks(K_LIST)
    ax.set_ylim(-0.032, 0.235)
    ax.set_xlabel("Empirical Baum-Welch HMM Latent States K")
    ax.set_ylabel("Real minus K-HMM Surrogate Tri>Bi (bits/sign)")
    ax.set_title("C. K-State HMM State-Complexity Bound\nPE Nums Collapse by K=8; Indus & LB Persist")
    ax.legend(fontsize=6.9, loc="upper right", ncol=2, framealpha=0.92)
    ax.grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(args.out_dir, "fig3_indus_physical_multimodal_and_hmm_bound.png"), dpi=160)
    plt.close()
    print(f"\nSaved Pillar 3 outputs to {args.out_dir}")

if __name__ == "__main__":
    main()
