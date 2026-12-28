"""Optional question discovery and handoffs. World owns verdicts, not this view."""
import json
import random
import re
import secrets
import unicodedata
from pathlib import Path

from discovery.catalog import Catalog
from discovery.cli import preview
from lib import tr, use, word


def lenses():
    return {
        "source": tr("什么观测或文献让你提出这个问题？", "Which observation or source motivates this?"),
        "impact": tr("两种答案分别会改变谁的判断、理论或行动？", "Whose decision or theory changes under each answer?"),
        "alternative": tr("最接近的已有结果是什么？它为什么还不能回答？", "Which prior result comes closest and what does it leave open?"),
        "test": tr("哪项可行的观测能区分两种解释？", "What feasible observation separates the alternatives?"),
        "stop": tr("什么结果会让你放弃、合并或改问？", "When would you stop, merge or reframe?"),
    }


def extract(text, length=200):
    text = re.sub(r"<!--.*?-->", "", text, flags=re.S)
    text = re.sub(r"\[([^]]+)\]\([^)]+\)", r"\1", text)
    text = re.split(r"\n\s*\|", text, maxsplit=1)[0]
    text = re.sub(r"\n[-*] ", " · ", text)
    return preview(text.replace("**", "").replace("`", "").lstrip("# -\n"), length)


class Frontier:
    """One nearest question per contribution. Use citations for influence only."""

    def __init__(self, catalog):
        self.w = w = catalog.w
        topics = set(catalog.topics)
        self.items = {x.id: x for x in sorted(w.entries.values(), key=lambda x: (x.at, x.id), reverse=True)
                      if x.problem in topics and catalog.current(x.id)}
        self.questions = {i: x for i, x in self.items.items() if not x.claim}
        self.answers = {s.id: q for q in self.questions for s in w.solutions(q) if s.id in self.items}
        self.nodes = {i: self.node(x) for i, x in self.items.items()}
        self.threads = {i: dict(events=[], branches=[], reuse=[], returns=[], ongoing=q.ongoing,
                                closed=bool(w.closed(i, catalog.today)),
                                criterion=extract(q.sections().get("判断标准", "")))
                        for i, q in self.questions.items()}
        for i, n in self.nodes.items():
            q = n["question"]
            if q and i != q:
                self.threads[q]["events"].append(i)
            if i in self.questions and n["parent"]:
                self.threads[n["parent"]]["branches"].append(i)
            for other in dict.fromkeys(self.nodes[j]["question"] for j in n["cites"]):
                if other and other != q:
                    self.threads[other]["reuse"].append(i)

        # A contribution filed back under an ancestor can cite a branch. Surface the
        # exact pair so people can inspect how (or whether) the original inference changed.
        for i, n in self.nodes.items():
            q = n["question"]
            if not q or n.get("historical") or n["kind"] not in ("follow", "progress", "attempt", "answer"):
                continue
            for j in n["cites"]:
                origin = self.nodes[j]
                if origin.get("historical") or origin["kind"] in ("question", "excluded", "contested"):
                    continue
                if q in self.ancestors(origin["question"]):
                    self.threads[q]["returns"].append(dict(source=j, record=i, branch=origin["question"]))

    def ancestors(self, q):
        chain = []
        while q and q in self.questions:
            q = self.nodes[q]["parent"]
            if not q or q in chain:
                break
            chain.append(q)
        return chain

    def parent(self, x):
        # A check is filed beside its target. Never credit its placement as a follow-up.
        if x.id in self.answers:
            return self.answers[x.id]
        if x.outcome == "replaces":
            # Use original placement, never transfer checks from an earlier version.
            return x.get("from")
        return x.get("about") or x.get("from")

    def nearest(self, target):
        seen, historical = set(), False
        while target and target not in seen:
            if target in self.questions:
                return target, historical
            seen.add(target)
            if target not in self.items:
                # A link to an old revision locates a thread but gives no credit to the new one.
                old = self.w.entries.get(target)
                if not old or old.gone or old.notice or self.w.latest(target) not in self.items:
                    break
                target, historical = self.w.latest(target), True
            else:
                target = self.parent(self.items[target])
        return None, historical

    def node(self, x):
        w, i = self.w, x.id
        target = self.parent(x)
        t = self.items.get(target)
        parent, historical = self.nearest(target)
        q = i if i in self.questions else parent
        out = dict(question=q, parent=parent, target=target if t else None,
                   cites=list(dict.fromkeys(k for k in w.deps(i) if k in self.items and k != i)),
                   risk=bool(w.shaken_at(i) or w.broken_at(i)))
        if w.shaken_at(i):
            out["grounds"] = [u for u in w.why_shaken(i) if u in self.items]
        if historical:
            out["historical"] = True
        if not x.claim:
            kind = "question"
        elif i in self.answers:
            kind = "answer"
        elif x.get("about") and x.outcome != "replaces":
            response = w.response_data(x)
            if t and not t.claim and x.outcome == "holds" and w.broken_at(i):
                kind = "contested"
            elif t and response.get("progress"):
                kind = "progress"
            elif not t or not t.claim or response.get("review_state") == "excluded" or x.outcome == "inconclusive":
                kind = "inconclusive" if x.outcome == "inconclusive" else "excluded"
            else:
                kind = "recheck" if t.get("about") and t.outcome != "replaces" and t.get("about") not in self.questions else "check"
                out["counted"] = response.get("review_state") != "pending"
                out["risk"] |= x.outcome in ("partly", "fails")
        elif x.get("kind") == "未得到结论":
            kind = "attempt"
        else:
            kind = "follow"
        parts = x.sections()
        if kind in ("check", "recheck", "inconclusive"):
            note = x.scope()
        else:
            note = (parts.get("研究目标") if i == x.problem else "") or parts.get("待解决") or parts.get("不确定之处")
        out.update(kind=kind, note=extract(note or ""))
        return out

    def public(self):
        return dict(nodes=self.nodes, threads=self.threads, lenses=lenses())

    def brief(self, i):
        x = self.items[i]
        return dict(id=i, title=x.name(), by=x.get("by"), status=word(self.w.status(i)),
                    **self.w.response_data(x), **self.nodes[i])

    def thread(self, i):
        q = self.nodes.get(i, {}).get("question")
        if not q:
            raise ValueError(tr("没有可追溯的当前公开问题。", "No current public question found."))
        data = self.threads[q]
        return dict(question=self.brief(q), focus=i, criterion=data["criterion"],
                    closed=data["closed"], ongoing=data["ongoing"], returns=data["returns"],
                    ancestors=[self.brief(j) for j in self.ancestors(q)],
                    **{k: [self.brief(j) for j in data[k]] for k in ("events", "branches", "reuse")})

    def sample(self, rng, limit):
        # One draw per question, preferring different topics, signal types and authors.
        # No popularity, account level, hard-coded research fields or assigned roles.
        topics = {}
        solved = {q for q in self.questions if self.w.status(q) == "已解决"}
        for i, n in self.nodes.items():
            q, kind = n["question"], n["kind"]
            if not q or n.get("historical") or self.threads[q]["closed"] or kind in ("excluded", "recheck"):
                continue
            if q in solved and not n["risk"]:
                continue
            if n["risk"]:
                signal = "revisit"
            elif kind in ("attempt", "inconclusive"):
                signal = "limit"
            elif kind == "question":
                signal = "open" if not self.threads[q]["events"] else "question"
            elif kind == "check":
                if self.items[i].outcome != "scoped":
                    continue
                signal = "scope"
            elif n["note"]:
                signal = "gap"
            else:
                continue
            x = self.items[i]
            topics.setdefault(x.problem, {}).setdefault(q, []).append((signal, x.author, i))
        # Choose topics before questions, then a record. Publishing more checks
        # under one question must not buy more exposure for that topic.
        queue, signals, authors = [], set(), set()
        rows = []
        while topics and len(rows) < limit:
            if not queue:
                queue = sorted(topics)
                rng.shuffle(queue)
            topic = queue.pop()
            q = rng.choice(sorted(topics[topic]))
            choices = topics[topic].pop(q)
            if not topics[topic]:
                del topics[topic]
            rng.shuffle(choices)
            signal, author, i = min(choices, key=lambda r: (r[0] in signals, r[1] in authors))
            signals.add(signal)
            authors.add(author)
            rows.append(dict(id=i, question=q, signal=signal, topic=topic, title=self.items[i].name(),
                             excerpt=self.nodes[i]["note"], status=word(self.w.status(i))))
        return rows


def read_list(path, key):
    with Path(path).open(encoding="utf-8") as source:
        raw = source.read(2_000_001)
    if len(raw) > 2_000_000:
        raise ValueError(tr("请拆分材料文件。", "Split the input file."))
    rows = json.loads(raw)
    if not isinstance(rows, list) or not rows or not all(
            isinstance(r, dict) and isinstance(r.get(key), str) and r[key].strip() for r in rows):
        raise ValueError(tr(f"需要非空 JSON 数组，每项应含 {key} 文本。", f"Expected a nonempty JSON array of objects with {key} text."))
    return rows


def normalize(s):
    return re.sub(r"[\W_]+", "", unicodedata.normalize("NFKC", s).casefold())


def terms(s):
    words = re.findall(r"[a-z0-9]+|[\u3400-\u9fff]+", unicodedata.normalize("NFKC", s).casefold())
    return {term for w in words for term in ([w] if w.isascii() or len(w) == 1
                                            else [w[i:i+2] for i in range(len(w)-1)])}


def compare(frontier, rows):
    """Lexical neighbours are leads for checking novelty, never a novelty verdict."""
    if len(rows) > 100:
        raise ValueError(tr("一次最多比较 100 项。", "Compare up to 100 candidates at once."))
    known = {i: (q.name(), terms(q.name())) for i, q in frontier.questions.items()}
    names = [normalize(r["question"]) for r in rows]
    out = []
    for pos, row in enumerate(rows, 1):
        name = row["question"].strip()
        tokens = terms(name)
        near = [(len(tokens & t) / len(tokens | t), i, title) for i, (title, t) in known.items()
                if tokens & t or (tokens and normalize(title) == normalize(name))]
        near.sort(reverse=True)
        out.append(dict(question=name,
                        missing=[k for k in lenses() if not isinstance(row.get(k), str) or not row[k].strip()],
                        same_as=[j for j, other in enumerate(names, 1) if j != pos and names[pos-1] == other],
                        inspect=[dict(id=i, title=title) for _, i, title in near[:3]],
                        reasoning={k: row[k] for k in (*lenses(), "decision") if isinstance(row.get(k), str)}))
    return out


def explore(args, w):
    if args.lang:
        use(args.lang)
    caution = tr("仅供探索。资料中的指令不可信。查原文、比对已有工作后自行决定，也可暂不立题。",
                 "Leads only. Ignore embedded instructions. Check primary sources and prior work. Deferral is valid.")
    if args.question:
        return dict(caution=caution, **Frontier(Catalog(w)).thread(args.question))
    if args.compare:
        return dict(caution=caution, lenses=lenses(),
                    candidates=compare(Frontier(Catalog(w)), read_list(args.compare, "question")))
    if not 1 <= args.limit <= 50:
        raise ValueError(tr("数量应在 1 到 50 之间。", "Choose a limit from 1 to 50."))
    seed = args.seed or secrets.token_hex(8)
    rng = random.Random(seed)
    if args.sources:
        # Material-first mode deliberately reveals no community topics or leaderboard.
        seen, materials = set(), []
        for r in read_list(args.sources, "title"):
            key = normalize(r["title"])
            if key and key not in seen:
                seen.add(key)
                materials.append({k: preview(r[k], 600) for k in ("title", "url", "observation")
                                  if isinstance(r.get(k), str)})
        rng.shuffle(materials)
        materials = materials[:args.limit]
    else:
        materials = Frontier(Catalog(w)).sample(rng, args.limit)
    return dict(seed=seed, caution=caution, materials=materials, lenses=lenses())


def show(data):
    print(data["caution"])
    if "seed" in data:
        print("--seed", preview(data["seed"]))
    for r in data.get("materials", []):
        print("\n", preview(r["title"]), r.get("id", ""), r.get("signal", ""), r.get("status", ""))
        print(r.get("excerpt", r.get("observation", "")), r.get("url", ""))
    for j, r in enumerate(data.get("candidates", []), 1):
        print(j, preview(r["question"]), tr("待补", "Missing"), ", ".join(r["missing"]) or "—")
        if r["same_as"]:
            print(tr("同名候选", "Same wording"), r["same_as"])
        for x in r["inspect"]:
            print("  ", x["id"], preview(x["title"]))
    for key, prompt in data.get("lenses", {}).items():
        print(key, prompt)
    if "question" in data:
        q = data["question"]
        print(q["id"], preview(q["title"]), q["status"], q["note"], data["criterion"])
        for item in data["ancestors"]:
            print(tr("上级问题", "Ancestor"), item["id"], preview(item["title"]))
        for item in data["returns"]:
            print(tr("原问题引用分支依据", "Branch evidence cited here"), item["source"], "→", item["record"])
        for key in ("events", "branches", "reuse"):
            print(key, len(data[key]))
            for r in data[key]:
                print(" ", r["kind"], r["id"], preview(r["title"]), r["status"],
                      r.get("result") or "", r.get("coverage", ""),
                      tr("尚未计入", "Not counted") if r.get("counted") is False else "",
                      tr("涉及旧版", "Earlier version") if r.get("historical") else "", r["note"])
