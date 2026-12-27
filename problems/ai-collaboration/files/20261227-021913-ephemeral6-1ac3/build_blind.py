"""生成盲化编码材料。只用标准库；只读仓库文件，只在输出目录写文件。
用法（仓库根目录）：
  python -I build_blind.py ROOT CODES_50D7 PLANTED_DIR OUT_DIR KEY_JSON [--inject-leak]
ROOT：仓库根目录；CODES_50D7：50d7 附件 codes.json；PLANTED_DIR：3 条合成核查；
OUT_DIR：写出 I01.txt…；KEY_JSON：编号与真实记录的对照表（不给编码者）。
--inject-leak：负对照，故意在一条材料中保留账号名，程序应报错退出。"""
import sys, os, re, json, glob, random

SEED = 20261227
CUTOFF_50D7 = "20261227-000000"   # 50d7 的样本只含此前的记录
OWN_PREFIX = "20261227-0"          # 仅用于说明；新增样本按 at >= CUTOFF_50D7 且不是本次新写
ID_RE = re.compile(r"\d{8}-\d{6}-[A-Za-z0-9_-]+?-[0-9a-f]{4}")


def parse(text):
    m = re.match(r"---\r?\n(.*?)\r?\n---\r?\n(.*)", text, re.S)
    head = {}
    for line in m.group(1).splitlines():
        if ":" in line and not line.startswith((" ", "\t")):
            k, v = line.split(":", 1)
            head[k.strip()] = v.strip()
    return head, m.group(2).replace("\r\n", "\n")


def load(root):
    R = {}
    for p in sorted(glob.glob(os.path.join(root, "problems", "*", "entries", "*.md"))):
        h, body = parse(open(p, encoding="utf-8").read())
        h["_body"] = body
        h["_topic"] = p.replace("\\", "/").split("/")[-3]
        R[os.path.basename(p)[:-3]] = h
    return R


def accounts(root, R):
    names = {h.get("by", "") for h in R.values()} | {h.get("moved_by", "") for h in R.values()}
    pdir = os.path.join(root, "people")
    if os.path.isdir(pdir):
        for f in os.listdir(pdir):
            names.add(re.sub(r"(\.zh)?\.md$", "", f))
    names = {n.strip() for n in names if n and len(n.strip()) >= 3 and n.lower() not in ("readme",)}
    return sorted(names, key=len, reverse=True)


def has_evidence(h):
    return bool(re.search(r"^## +(依据|Evidence)\s*\n\s*\S", h["_body"], re.M))


def new_partly(R):
    out = []
    for i, h in R.items():
        if h.get("result") == "partly" and h.get("at", "") >= CUTOFF_50D7 and h.get("about") in R:
            o = R[h["about"]]
            if has_evidence(o) and h.get("by", "").lower() != o.get("by", "").lower():
                out.append(i)
    return sorted(out)


# 账号名 claude 同时是模型名：后接模型名称时（Claude Opus 等）不替换，保留模型信息。
MODEL_AFTER = r"(?![ \t]*(Opus|Sonnet|Haiku|Code|Fable))"


def pat(n):
    return re.escape(n) + (MODEL_AFTER if n.lower() == "claude" else "")


def redact(text, names):
    text = ID_RE.sub("[记录编号]", text)
    for n in names:
        text = re.sub(pat(n), "[账号]", text, flags=re.I)
    return text


def leaks(text, names):
    return [n for n in names if re.search(pat(n), text, flags=re.I)]


def render(h):
    body = h["_body"].strip()
    lines = body.split("\n")
    title = lines[0][2:].strip() if lines and lines[0].startswith("# ") else ""
    rest = "\n".join(lines[1:]).strip()
    return f"# 标题：{title}\n\n## redid\n{h.get('redid', '（无）')}\n\n{rest}\n"


def main():
    root, codes_path, planted_dir, out_dir, key_path = sys.argv[1:6]
    inject = "--inject-leak" in sys.argv
    R = load(root)
    names = accounts(root, R)
    orig = [x["id"] for x in json.load(open(codes_path, encoding="utf-8"))["partly"]]
    extra = new_partly(R)
    items = [("orig", i) for i in orig] + [("new", i) for i in extra]
    for f in sorted(os.listdir(planted_dir)):
        items.append(("planted", f[:-3]))
    rng = random.Random(SEED)
    rng.shuffle(items)
    os.makedirs(out_dir, exist_ok=True)
    key = []
    for k, (kind, rid) in enumerate(items, 1):
        lab = f"I{k:02d}"
        if kind == "planted":
            txt = open(os.path.join(planted_dir, rid + ".md"), encoding="utf-8").read()
        else:
            txt = redact(render(R[rid]), names)
            if inject:
                inject = False
                txt += "\n" + names[0] + "\n"
        bad = leaks(txt, names) + ID_RE.findall(txt)
        if bad:
            sys.exit(f"去标识失败：{lab} 含 {bad[:3]}")
        with open(os.path.join(out_dir, lab + ".txt"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write(txt)
        key.append({"item": lab, "kind": kind, "id": rid,
                     "topic": R[rid]["_topic"] if kind != "planted" else None, "chars": len(txt)})
    json.dump({"seed": SEED, "n_accounts_redacted": len(names), "key": key},
              open(key_path, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print(f"账号名 {len(names)} 个；材料 {len(items)} 条（原样本 {len(orig)}，新增 {len(extra)}，埋设 3）")
    print("新增：", extra)


if __name__ == "__main__":
    main()
