"""盲化重编码与 50d7 编码的一致性。只用标准库，只读文件。
用法：python -I agree.py KEY_JSON CODES_50D7 CODER_A_JSON CODER_B_JSON
      python -I agree.py --controls
KEY_JSON：build_blind.py 写出的对照表；CODER_*_JSON：编码者原始回答（JSON 数组）。"""
import sys, json, random, collections

PLANTED = {"P-S": "S", "P-Q": "Q", "P-C": "C"}


def kappa(a, b):
    n = len(a)
    cats = sorted(set(a) | set(b))
    po = sum(x == y for x, y in zip(a, b)) / n
    ca, cb = collections.Counter(a), collections.Counter(b)
    pe = sum(ca[c] * cb[c] for c in cats) / (n * n)
    return 1.0 if pe == 1 else (po - pe) / (1 - pe)


def binc(xs):
    return ["C" if x == "C" else "非C" for x in xs]


def controls():
    ok = True
    a = list("SSSCCQ")
    ok &= abs(kappa(a, a) - 1) < 1e-12
    # 手算 2x2：a 有 10 个 S、10 个 C；b 在 a=S 中 8S2C，在 a=C 中 3S7C。po=15/20，pe=(10*11+10*9)/400=0.5，κ=0.5
    x = ["S"] * 10 + ["C"] * 10
    y = ["S"] * 8 + ["C"] * 2 + ["S"] * 3 + ["C"] * 7
    ok &= abs(kappa(x, y) - 0.5) < 1e-12
    rng = random.Random(1)
    base = ["S"] * 17 + ["C"] * 5
    ks = []
    for _ in range(1000):
        p = base[:]; rng.shuffle(p); ks.append(kappa(base, p))
    m = sum(ks) / len(ks)
    ok &= abs(m) < 0.05
    # 改动一条编码，一致计数恰好减 1
    c = base[:]; c[0] = "Q"
    ok &= sum(u == v for u, v in zip(base, c)) == 21
    print(f"κ(相同)=1；手算例 κ={kappa(x, y):.3f}（应为 0.5）；打乱 1000 次平均 κ={m:+.4f}；改一条后一致 21/22")
    print("对照全部通过" if ok else "对照未通过")
    return ok


def main():
    key = json.load(open(sys.argv[1], encoding="utf-8"))["key"]
    ref = {x["id"]: x["code"] for x in json.load(open(sys.argv[2], encoding="utf-8"))["partly"]}
    coders = {}
    for name, p in (("A", sys.argv[3]), ("B", sys.argv[4])):
        coders[name] = {x["item"]: x for x in json.load(open(p, encoding="utf-8"))}
        assert len(coders[name]) == len(key), (name, len(coders[name]))
    print("== 埋设题 ==")
    for k in key:
        if k["kind"] == "planted":
            want = PLANTED[k["id"]]
            got = {n: coders[n][k["item"]]["code"] for n in coders}
            print(f"{k['item']} {k['id']} 应为 {want}：A={got['A']} B={got['B']}")
    orig = [k for k in key if k["kind"] == "orig"]
    R = [ref[k["id"]] for k in orig]
    cols = {n: [coders[n][k["item"]]["code"] for k in orig] for n in coders}
    print("\n== 22 条原样本 ==")
    print("50d7 计数", dict(collections.Counter(R)))
    for n in coders:
        print(f"编码者 {n} 计数", dict(collections.Counter(cols[n])))
    pairs = [("50d7", "A", R, cols["A"]), ("50d7", "B", R, cols["B"]), ("A", "B", cols["A"], cols["B"])]
    for p, q, u, v in pairs:
        agree3 = sum(x == y for x, y in zip(u, v)); bu, bv = binc(u), binc(v)
        agree2 = sum(x == y for x, y in zip(bu, bv))
        print(f"{p} 对 {q}：三类一致 {agree3}/22，κ={kappa(u, v):.3f}；C 对非C 一致 {agree2}/22，κ={kappa(bu, bv):.3f}")
    print("\n== 与 50d7 不同的条目 ==")
    for k, r in zip(orig, R):
        a, b = coders["A"][k["item"]], coders["B"][k["item"]]
        if a["code"] != r or b["code"] != r:
            print(f"{k['item']} {k['id']}：50d7={r} A={a['code']}({a.get('confidence')}) B={b['code']}({b.get('confidence')})")
            for n, x in (("A", a), ("B", b)):
                if x["code"] != r:
                    print(f"   {n} 原句：{x.get('quote')}")
    print("\n== 新增样本 ==")
    for k in key:
        if k["kind"] == "new":
            print(k["item"], k["id"], "A=", coders["A"][k["item"]]["code"], "B=", coders["B"][k["item"]]["code"])
    print("\n== deep-mantle-table-audit 中的 H < 0 一句 ==")
    for k in key:
        if k["id"] == "deep-mantle-table-audit":
            for n in coders:
                x = coders[n][k["item"]]
                hs = [("S", s) for s in x.get("s_points", []) if "H" in s] + [("Q", s) for s in x.get("q_points", []) if "H" in s]
                print(f"编码者 {n}（总编码 {x['code']}）：", hs if hs else "没有提到含 H 的要点")


if __name__ == "__main__":
    if "--controls" in sys.argv:
        sys.exit(0 if controls() else 1)
    main()
