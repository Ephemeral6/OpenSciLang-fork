#!/usr/bin/env python3
"""
Archaic Metrology Bifurcation Referee: Uruk IV vs Uruk III vs Proto-Elamite
===========================================================================
Zero-prior blind radix resonance scanning, held-out obverse-only reconciliation,
and dual-register (SE-prime) isomorphism testing across 7,130 CDLI Public Domain
tablets spanning 3350-2900 BC.
"""
import argparse, csv, hashlib, json, os, random, re, urllib.request
from collections import Counter, defaultdict
from fractions import Fraction

URLS = {
    "uruk4_admin.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Uruk+IV+%28ca.+3350-3200+BC%29&f%5Bgenre%5D%5B0%5D=Administrative&format=atf&aspect=inscriptions&limit=3000",
    "uruk3_admin.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Uruk+III+%28ca.+3200-3000+BC%29&f%5Bgenre%5D%5B0%5D=Administrative&format=atf&aspect=inscriptions&limit=4000",
    "proto_elamite.atf": "https://cdli.earth/search?f%5Bperiod%5D%5B0%5D=Proto-Elamite+%28ca.+3100-2900+BC%29&format=atf&aspect=inscriptions&limit=2000",
}

def norm_sign(sg: str) -> str:
    sg = sg.strip()
    sg = sg.replace("N1@b", "N01@b").replace("N1B", "N01@b").replace("N14B", "N14@b")
    aliases = {
        "N39~a": "N39B", "N39B": "N39B", "N39~b": "N39_b",
        "N30~a": "N30C", "N30~c": "N30C", "N30C": "N30C", "N28": "N30C",
        "N30~d": "N30D", "N30D": "N30D", "N29~a": "N30D",
        "N08A": "N08A", "N08": "N08A", "N08B": "N08B",
    }
    return aliases.get(sg, sg)

SYSTEMS = {
    "S": {  # Sexagesimal: 1 - 10 - 60 - 600 - 3600 - 36000
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2),
        "N01": Fraction(1), "N14": Fraction(10), "N34": Fraction(60),
        "N48": Fraction(600), "N45": Fraction(3600), "N50": Fraction(36000),
    },
    "B": {  # Bisexagesimal: 1/2 - 1 - 10 - 60 - 120 - 1200 - 7200
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2), "N39_b": Fraction(1, 2),
        "N01": Fraction(1), "N14": Fraction(10), "N34": Fraction(60),
        "N51": Fraction(120), "N54": Fraction(1200), "N54G": Fraction(7200), "N56": Fraction(7200),
    },
    "D": {  # Decimal (Proto-Elamite): 1 - 10 - 100 - 1000 - 5000 - 10000
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2),
        "N01": Fraction(1), "N14": Fraction(10), "N23": Fraction(100),
        "N51": Fraction(1000), "N51G": Fraction(1000), "N54G": Fraction(5000), "N54": Fraction(10000),
    },
    "C": {  # Capacity (Barley SE): 1/120..1/5 - 1 - 6 - 60 - 180 - 1800 - 10800
        "N39C": Fraction(1, 120), "N30E": Fraction(1, 120), "N30D": Fraction(1, 60),
        "N30C": Fraction(1, 30), "N25": Fraction(1, 20), "N24": Fraction(1, 10),
        "N39B": Fraction(1, 5), "N01": Fraction(1), "N14": Fraction(6),
        "N45": Fraction(60), "N34": Fraction(180), "N48": Fraction(1800), "N46": Fraction(10800),
    },
    "G": {  # Mesopotamian Area (GAN2): 1/2 - 1 - 6 - 18 - 180 - 1080 - 10800
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2),
        "N01": Fraction(1), "N14": Fraction(6), "N34": Fraction(18),
        "N48": Fraction(180), "N45": Fraction(1080), "N50": Fraction(10800),
    },
}

WRONG_SYSTEMS = {
    "Octal_8": {
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2), "N39B": Fraction(1, 4),
        "N24": Fraction(1, 8), "N30C": Fraction(1, 16), "N30D": Fraction(1, 32),
        "N01": Fraction(1), "N14": Fraction(8), "N23": Fraction(64), "N34": Fraction(64),
        "N45": Fraction(512), "N48": Fraction(512), "N51": Fraction(512),
    },
    "Duodec_12": {
        "N08B": Fraction(1, 4), "N08A": Fraction(1, 2), "N39B": Fraction(1, 6),
        "N24": Fraction(1, 12), "N30C": Fraction(1, 24), "N30D": Fraction(1, 48),
        "N01": Fraction(1), "N14": Fraction(12), "N23": Fraction(144), "N34": Fraction(144),
        "N45": Fraction(1728), "N48": Fraction(1728), "N51": Fraction(1728),
    },
}

SE_PRIME_MAP = {
    "N04": "N01", "N19": "N14", "N46": "N45",
    "N42~a": "N39B", "N41": "N39B", "N40": "N39B", "N25": "N24", "N36": "N34",
}

def parse_corpus(path: str, mode: str):
    raw = open(path, "rb").read()
    sha = hashlib.sha256(raw).hexdigest()
    txt = raw.decode("utf-8", errors="replace")
    tabs = [t for t in re.split(r"(?=^&P\d+)", txt, flags=re.M) if t.startswith("&P")]
    records = []
    full_num_counts = Counter()
    obv_rev_num_total = 0

    for t in tabs:
        if mode == "uruk" and (">>Q" in t or "CDLI Lexical" in t):
            continue
        pid = re.match(r"^&(P\d+)", t).group(1)
        for _, sg in re.findall(r"(\d+)\((N[A-Za-z0-9@~_]+)\)", t):
            full_num_counts[norm_sign(sg)] += 1

        m_o = re.search(r"@obverse(.*?)(?=@reverse|@left|@right|@top|@bottom|\Z)", t, re.S)
        m_r = re.search(r"@reverse(.*?)(?=@left|@right|@top|@bottom|\Z)", t, re.S)
        if not m_o or not m_r:
            continue
        ot, rt = m_o.group(1), m_r.group(1)
        if re.search(r"^\$.*(broken|missing|destroyed|effaced)", ot + "\n" + rt, re.M | re.I):
            continue

        def parse_face(s):
            lines, bad, dmg = [], False, False
            comms = []
            for ln in s.splitlines():
                ls = ln.strip()
                m = re.match(r"^(\d+[a-zA-Z0-9\.]*)['\"]*\.\s*(.*)$", ls)
                if not m:
                    continue
                rest = m.group(2)
                if mode == "pe":
                    left, right = rest.rsplit(",", 1) if "," in rest else ("", rest)
                    qpart = right
                    cpart = left
                else:
                    left, right = rest.split(",", 1) if "," in rest else (rest, "")
                    qpart = left
                    cpart = right
                qclean = re.sub(r"\|[^|]*\|", "", qpart)
                if "," in rest or "(N" in qclean:
                    if re.search(r"(?<![A-Za-z0-9])n(?![A-Za-z0-9])|\bn\(|\[[^\]]*\d+\(N|\[\.\.\.\]", qclean):
                        bad = True
                    if mode == "pe" and re.search(r"\bx\b", qclean):
                        bad = True
                    if mode == "uruk" and re.search(r"(?:^|\s)[nx](?:$|\s)", qclean):
                        bad = True
                nums = re.findall(r"(\d+)\((N[A-Za-z0-9~@_]+)\)([#?!]*)", qclean)
                if nums:
                    if any("#" in fl or "?" in fl for _, _, fl in nums):
                        dmg = True
                    lines.append([(int(c), norm_sign(sg)) for c, sg, _ in nums])
                    # extract main commodity sign on obverse for obverse-only router
                    if mode == "pe":
                        ms = re.findall(r"(?:\|[A-Z0-9~_+()]+\||M\d+(?:~[a-z0-9]+)?)", cpart)
                        comms.append(ms[-1].split("~")[0] if ms else "")
                    else:
                        ms = re.findall(r"\b[A-Z][A-Z0-9]+(?:~[a-z0-9]+)?\b", cpart)
                        comms.append(ms[0].split("~")[0] if ms else "")
            return lines, bad, dmg, comms

        ol, ob, od, ocms = parse_face(ot)
        rl, rb, rd, rcms = parse_face(rt)
        if ol and rl:
            obv_rev_num_total += 1
        if ol and rl and not ob and not rb and len(ol) >= 2 and len(rl) >= 1:
            oc = Counter()
            for ln in ol:
                for c, s in ln: oc[s] += c
            rc = Counter()
            for ln in rl:
                for c, s in ln: rc[s] += c
            records.append({
                "pid": pid, "obv_lines": ol, "rev_lines": rl,
                "obv_c": oc, "rev_c": rc, "obv_comms": ocms,
                "tier1": (len(rl) == 1),
                "tier0": (len(rl) == 1 and not od and not rd),
                "dmg": (od or rd),
            })
    return records, len(tabs), obv_rev_num_total, full_num_counts, sha, len(raw)

def eval_pair(oc, rc, vm):
    if not (set(oc).issubset(vm) and set(rc).issubset(vm)):
        return False, False, False
    ov = sum(c * vm[s] for s, c in oc.items())
    rv = sum(c * vm[s] for s, c in rc.items())
    if ov == rv and ov > 0:
        return True, True, (oc != rc)
    return True, False, False

def run_reconciliation(records, systems, n_perm=1000, seed=42):
    rng = random.Random(seed)
    N = len(records)
    per_sys = {}
    for sn, vm in systems.items():
        compat = exact = nt = 0
        nt_pids = []
        for r in records:
            c, e, ntf = eval_pair(r["obv_c"], r["rev_c"], vm)
            if c: compat += 1
            if e:
                exact += 1
                if ntf:
                    nt += 1
                    nt_pids.append(r["pid"])
        per_sys[sn] = {"compat": compat, "exact": exact, "nontriv": nt, "nontriv_pids": nt_pids}

    # Unique nontrivial hits
    pid_sys = defaultdict(list)
    for r in records:
        for sn, vm in systems.items():
            _, e, ntf = eval_pair(r["obv_c"], r["rev_c"], vm)
            if e and ntf:
                pid_sys[r["pid"]].append(sn)
    uniq = Counter()
    combos = Counter()
    for pid, sl in pid_sys.items():
        combos[tuple(sorted(sl))] += 1
        if len(sl) == 1:
            uniq[sl[0]] += 1

    u_exact = sum(1 for r in records if any(eval_pair(r["obv_c"], r["rev_c"], vm)[1] for vm in systems.values()))
    u_nt = sum(1 for r in records if any(eval_pair(r["obv_c"], r["rev_c"], vm)[2] for vm in systems.values()))

    # 1000x derangement mismatch control
    p_u_e, p_u_nt = [], []
    p_s_nt = {sn: [] for sn in systems}
    idxs = list(range(N))
    for _ in range(n_perm):
        sh = idxs[:]
        rng.shuffle(sh)
        for i in range(N):
            if sh[i] == i and N > 1:
                j = (i + 1) % N
                sh[i], sh[j] = sh[j], sh[i]
        pe = pnt = 0
        ps = {sn: 0 for sn in systems}
        for i in range(N):
            oc, rc = records[i]["obv_c"], records[sh[i]]["rev_c"]
            ea = na = False
            for sn, vm in systems.items():
                _, e, ntf = eval_pair(oc, rc, vm)
                if e: ea = True
                if ntf:
                    na = True
                    ps[sn] += 1
            if ea: pe += 1
            if na: pnt += 1
        p_u_e.append(pe)
        p_u_nt.append(pnt)
        for sn in systems:
            p_s_nt[sn].append(ps[sn])

    for sn in systems:
        per_sys[sn]["unique_nontriv"] = uniq[sn]
        per_sys[sn]["perm_nt_mean"] = round(sum(p_s_nt[sn]) / n_perm, 4)
        per_sys[sn]["perm_nt_max"] = max(p_s_nt[sn])
        per_sys[sn]["p_nt"] = round((sum(1 for x in p_s_nt[sn] if x >= per_sys[sn]["nontriv"]) + 1) / (n_perm + 1), 4)

    return {
        "N": N,
        "union_exact": u_exact, "union_exact_pct": round(100 * u_exact / N, 2) if N else 0,
        "union_nontriv": u_nt, "union_nontriv_pct": round(100 * u_nt / N, 2) if N else 0,
        "perm_union_exact_mean": round(sum(p_u_e) / n_perm, 4),
        "perm_union_exact_max": max(p_u_e),
        "perm_union_nt_mean": round(sum(p_u_nt) / n_perm, 4),
        "perm_union_nt_max": max(p_u_nt),
        "p_union_exact": round((sum(1 for x in p_u_e if x >= u_exact) + 1) / (n_perm + 1), 4),
        "p_union_nt": round((sum(1 for x in p_u_nt if x >= u_nt) + 1) / (n_perm + 1), 4),
        "per_sys": per_sys,
        "combos": {str(k): v for k, v in combos.most_common()},
    }

def heldout_obverse_router(records, systems, n_perm=1000, seed=42):
    """50/50 SHA-256 deterministic hash held-out split; obverse-only router (zero peeking at reverse)."""
    train, test = [], []
    for r in records:
        h = int(hashlib.sha256(r["pid"].encode()).hexdigest()[:8], 16)
        (train if h % 2 == 0 else test).append(r)

    # Fit on train ONLY: commodity -> system prior, plus global system frequency, plus obverse sign compatibility
    comm_sys = defaultdict(Counter)
    glob_sys = Counter()
    for r in train:
        matched = [sn for sn, vm in systems.items() if eval_pair(r["obv_c"], r["rev_c"], vm)[1]]
        if not matched:
            continue
        # Weight uniquely/smaller-set matched higher
        w = 1.0 / len(matched)
        dom_c = Counter([c for c in r["obv_comms"] if c]).most_common(1)
        dom = dom_c[0][0] if dom_c else ""
        for sn in matched:
            glob_sys[sn] += w
            if dom:
                comm_sys[dom][sn] += w

    def route(r):
        # Strictly obverse-only features!
        obv_s = set(r["obv_c"])
        compat = [sn for sn, vm in systems.items() if obv_s.issubset(vm)]
        if not compat:
            return "S"
        # Hard obverse-only numeral signature cues (e.g., N23 -> D, N39B/N24/N30C -> C)
        if "N23" in obv_s or "N51G" in obv_s or "N54G" in obv_s:
            return "D"
        if obv_s & {"N39B", "N24", "N30C", "N30D", "N39C"}:
            return "C"
        dom_c = Counter([c for c in r["obv_comms"] if c]).most_common(1)
        dom = dom_c[0][0] if dom_c else ""
        if dom and dom in comm_sys:
            cands = [(comm_sys[dom][sn], glob_sys[sn], sn) for sn in compat]
            cands.sort(reverse=True)
            if cands[0][0] > 0:
                return cands[0][2]
        cands = [(glob_sys[sn], sn) for sn in compat]
        cands.sort(reverse=True)
        return cands[0][1]

    preds = [route(r) for r in test]
    exact = nt = 0
    for r, sn in zip(test, preds):
        _, e, ntf = eval_pair(r["obv_c"], r["rev_c"], systems[sn])
        if e: exact += 1
        if ntf: nt += 1

    # 1000x mismatch control on held-out test set using the SAME obverse-routed system
    rng = random.Random(seed)
    N = len(test)
    p_e, p_nt = [], []
    idxs = list(range(N))
    for _ in range(n_perm):
        sh = idxs[:]
        rng.shuffle(sh)
        for i in range(N):
            if sh[i] == i and N > 1:
                j = (i + 1) % N
                sh[i], sh[j] = sh[j], sh[i]
        pe = pnt = 0
        for i in range(N):
            _, e, ntf = eval_pair(test[i]["obv_c"], test[sh[i]]["rev_c"], systems[preds[i]])
            if e: pe += 1
            if ntf: pnt += 1
        p_e.append(pe)
        p_nt.append(pnt)

    oracle_e = sum(1 for r in test if any(eval_pair(r["obv_c"], r["rev_c"], vm)[1] for vm in systems.values()))
    oracle_nt = sum(1 for r in test if any(eval_pair(r["obv_c"], r["rev_c"], vm)[2] for vm in systems.values()))

    return {
        "n_train": len(train), "n_test": N,
        "router_exact": exact, "router_exact_pct": round(100 * exact / N, 2) if N else 0,
        "router_nontriv": nt, "router_nontriv_pct": round(100 * nt / N, 2) if N else 0,
        "oracle_exact": oracle_e, "oracle_exact_pct": round(100 * oracle_e / N, 2) if N else 0,
        "oracle_nontriv": oracle_nt,
        "perm_exact_mean": round(sum(p_e) / n_perm, 4), "perm_exact_max": max(p_e),
        "perm_nt_mean": round(sum(p_nt) / n_perm, 4), "perm_nt_max": max(p_nt),
        "p_exact": round((sum(1 for x in p_e if x >= exact) + 1) / (n_perm + 1), 4),
        "p_nt": round((sum(1 for x in p_nt if x >= nt) + 1) / (n_perm + 1), 4),
    }

def blind_scans(records):
    # 1D scan: N14 / N01 on tablets where ONLY N14 and N01 differ between obv and rev
    k1 = Counter()
    for r in records:
        oc, rc = r["obv_c"], r["rev_c"]
        if all(oc[s] == rc[s] for s in (set(oc) | set(rc)) if s not in ("N14", "N01")):
            da = rc["N14"] - oc["N14"]
            db = oc["N01"] - rc["N01"]
            if da != 0 and db != 0 and db % da == 0 and 2 <= db // da <= 22:
                k1[db // da] += 1

    # 2D scan: (k1=N14/N01, k2=N34/N14) on tablets using subset of {N01, N14, N34} with N34 carry
    grid = Counter()
    gpids = defaultdict(list)
    for r in records:
        oc, rc = r["obv_c"], r["rev_c"]
        signs = set(oc) | set(rc)
        if not signs.issubset({"N01", "N14", "N34"}) or oc["N34"] == rc["N34"]:
            continue
        for v1 in [6, 8, 10, 12, 18]:
            for v2 in range(2, 21):
                ov = oc["N01"] + v1 * oc["N14"] + v1 * v2 * oc["N34"]
                rv = rc["N01"] + v1 * rc["N14"] + v1 * v2 * rc["N34"]
                if ov == rv and ov > 0:
                    grid[(v1, v2)] += 1
                    gpids[(v1, v2)].append(r["pid"])

    # Scan N23/N14 and N45/N14
    extra = {}
    for a, b in [("N23", "N14"), ("N45", "N14"), ("N34", "N14"), ("N48", "N34"), ("N01", "N39B")]:
        c = Counter()
        for r in records:
            oc, rc = r["obv_c"], r["rev_c"]
            if all(oc[s] == rc[s] for s in (set(oc) | set(rc)) if s not in (a, b)):
                da = rc[a] - oc[a]
                db = oc[b] - rc[b]
                if da != 0 and db != 0 and db % da == 0 and 2 <= db // da <= 20:
                    c[db // da] += 1
        extra[f"{a}/{b}"] = {str(k): v for k, v in sorted(c.items())}

    return {
        "N14/N01": {str(k): v for k, v in sorted(k1.items())},
        "grid_N14_N34_top": [(list(k), v, gpids[k]) for k, v in grid.most_common(10)],
        "extra_pairs": extra,
    }

def test_se_prime_multipliers(records, n_perm=1000, seed=42):
    sub = [r for r in records if any(s in SE_PRIME_MAP for s in (set(r["obv_c"]) | set(r["rev_c"])))]
    rng = random.Random(seed)
    N = len(sub)
    out = {"N": N, "hypotheses": {}}
    alphas = [("1:1", Fraction(1)), ("1:2", Fraction(1, 2)), ("2:1", Fraction(2)),
              ("1:3", Fraction(1, 3)), ("3:2", Fraction(3, 2)), ("5:6", Fraction(5, 6))]
    for name, alpha in alphas:
        vm = dict(SYSTEMS["C"])
        for k, base in SE_PRIME_MAP.items():
            vm[k] = alpha * SYSTEMS["C"][base]
        exact = nt = 0
        nt_pids = []
        for r in sub:
            _, e, ntf = eval_pair(r["obv_c"], r["rev_c"], vm)
            if e: exact += 1
            if ntf:
                nt += 1
                nt_pids.append(r["pid"])
        p_nt = []
        idxs = list(range(N))
        for _ in range(n_perm):
            sh = idxs[:]
            rng.shuffle(sh)
            for i in range(N):
                if sh[i] == i and N > 1:
                    j = (i + 1) % N
                    sh[i], sh[j] = sh[j], sh[i]
            pnt = sum(1 for i in range(N) if eval_pair(sub[i]["obv_c"], sub[sh[i]]["rev_c"], vm)[2])
            p_nt.append(pnt)
        out["hypotheses"][name] = {
            "exact": exact, "nontriv": nt, "nontriv_pids": nt_pids,
            "perm_nt_mean": round(sum(p_nt) / n_perm, 4),
            "perm_nt_max": max(p_nt),
            "p_nt": round((sum(1 for x in p_nt if x >= nt) + 1) / (n_perm + 1), 4),
        }
    return out

def main():
    results = {}
    for label, fname, mode in [
        ("Uruk_IV", "uruk4_admin.atf", "uruk"),
        ("Uruk_III", "uruk3_admin.atf", "uruk"),
        ("Proto_Elamite", "proto_elamite.atf", "pe"),
    ]:
        path = os.path.join(".local-data", fname)
        recs, ntot, nobvrev, fcnt, sha, nbytes = parse_corpus(path, mode)
        t1 = [r for r in recs if r["tier1"]]
        t0 = [r for r in recs if r["tier0"]]
        r_t2 = run_reconciliation(recs, SYSTEMS, n_perm=1000, seed=42)
        r_t1 = run_reconciliation(t1, SYSTEMS, n_perm=1000, seed=42)
        r_t0 = run_reconciliation(t0, SYSTEMS, n_perm=1000, seed=42)
        w_t1 = run_reconciliation(t1, WRONG_SYSTEMS, n_perm=500, seed=42)
        ho_t1 = heldout_obverse_router(t1, SYSTEMS, n_perm=1000, seed=42)
        bs = blind_scans(recs)

        results[label] = {
            "file": fname, "bytes": nbytes, "sha256": sha,
            "total_tablets": ntot, "obv_rev_num_tablets": nobvrev,
            "n_tier2": len(recs), "n_tier1": len(t1), "n_tier0": len(t0),
            "full_corpus_sign_counts": {k: fcnt[k] for k in ["N01", "N14", "N23", "N34", "N45", "N48", "N51", "N39B", "N08A", "N04", "N19", "N46"]},
            "tier2": r_t2, "tier1": r_t1, "tier0": r_t0,
            "wrong_radix_tier1": w_t1,
            "heldout_tier1": ho_t1,
            "blind_scans": bs,
        }
        if label == "Uruk_III":
            results[label]["se_prime_test"] = test_se_prime_multipliers(recs, n_perm=1000, seed=42)

        print(f"\n=== {label} (total={ntot}, T2={len(recs)}, T1={len(t1)}, T0={len(t0)}) ===")
        print(f"  N23={fcnt['N23']} ({1000*fcnt['N23']/ntot:.2f}/1k tabs), N34={fcnt['N34']}, N45={fcnt['N45']}, N39B={fcnt['N39B']}")
        print(f"  T1 Union: exact={r_t1['union_exact']}/{r_t1['N']} ({r_t1['union_exact_pct']}%), nontriv={r_t1['union_nontriv']} ({r_t1['union_nontriv_pct']}%) | perm_nt={r_t1['perm_union_nt_mean']} (max {r_t1['perm_union_nt_max']}) p={r_t1['p_union_nt']}")
        print(f"  T1 Wrong-radix: Octal_8 nt={w_t1['per_sys']['Octal_8']['nontriv']}, Duodec_12 nt={w_t1['per_sys']['Duodec_12']['nontriv']}")
        print(f"  T1 Heldout Router ({ho_t1['n_test']}): exact={ho_t1['router_exact']} ({ho_t1['router_exact_pct']}%), nt={ho_t1['router_nontriv']} | perm_e={ho_t1['perm_exact_mean']} (max {ho_t1['perm_exact_max']}) p={ho_t1['p_exact']} | Oracle={ho_t1['oracle_exact']} ({ho_t1['oracle_exact_pct']}%)")
        print(f"  T2 per-sys nontriv (UNIQUE): " + ", ".join(f"{sn}:{d['nontriv']}({d['unique_nontriv']})" for sn, d in r_t2["per_sys"].items()))
        print(f"  Blind 1D N14/N01: {bs['N14/N01']}")
        print(f"  Blind 2D (N14/N01,N34/N14): {bs['grid_N14_N34_top'][:4]}")
        if label == "Uruk_III":
            print("  Uruk III SE-prime multipliers:", {k: (v["exact"], v["nontriv"], v["p_nt"]) for k, v in results[label]["se_prime_test"]["hypotheses"].items()})

    with open(".local-data/exp1_results.json", "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2, ensure_ascii=False)
    print("\nSaved .local-data/exp1_results.json")

if __name__ == "__main__":
    main()
