"""Topic-level evidence summaries. Catalog owns visibility, World owns verdicts."""
from collections import Counter
import re

from discovery import crystals
from lib import PARTIAL, UNVERIFIED, code_blocks, tr, word


def excerpt(text, size=180):
    """Keep a short attributed passage, without copying code, tables or link targets."""
    text = re.sub(r"<!--.*?(?:-->|\Z)", "", text, flags=re.S)
    for fence, lines, closed in code_blocks(text):
        if fence:
            if not closed:
                break
            continue
        for line in lines:
            s = line.strip()
            if not s or s.startswith(("|", ">", "![", "#", "$$")):
                continue
            s = re.sub(r"^(?:[-*+]|\d+[.)])\s+", "", s)
            s = re.sub(r"!?\[([^\]]{1,240})\]\([^)]*\)", r"\1", s)
            s = " ".join(s.replace("**", "").replace("~~", "").replace(chr(96), "").split())
            if s and not s.endswith(("：", ":")):
                return s if len(s) <= size else s[:size - 1] + "…"
    return ""


def original_result(w, x):
    """A revision of a check remains a check, even if it has an Evidence section."""
    seen = set()
    while x.outcome == "replaces":
        if x.id in seen:
            return False
        seen.add(x.id)
        x = w.entries.get(x.get("about"))
        if not x:
            return False
    if not x.get("about"):
        return True
    target = w.entries.get(x.get("about"))
    return bool(target and not target.claim and not target.gone and x.outcome == "holds")


def check_note(r):
    if r.correction:
        return tr(r.correction["zh"], r.correction["en"])
    field = "disagreement" if r.outcome in ("fails", "partly") else "unchecked"
    return r.field(field, r.get(field)) or r.name()


def review(c, topic):
    """A compact selection, never an inferred scientific verdict or a second thread index."""
    if topic not in c.open:
        return None
    w = c.w
    root = w.entries[topic]
    records = c.records(topic)
    counts = Counter()
    first = {}
    focus = {}
    checks = {}
    latest = None
    for x in records:  # Catalog is newest first, with ID as the tie breaker.
        if not x.claim:
            if c.active(x):
                counts["open"] += 1
                first.setdefault("question", x)
            continue
        if x.get("kind") == "未得到结论":
            counts["attempts"] += 1
            first.setdefault("attempt", x)
            continue
        if not original_result(w, x):
            continue
        status = w.status(x.id)
        if w.withdrawn_evidence(x.id):
            kind = "risk"
        elif status == w.conclude({"holds"}):
            kind = "full"
        elif status == PARTIAL:
            kind = "partial"
        elif status == UNVERIFIED:
            kind = "unchecked"
        else:
            kind = "risk"
        counts[kind] += 1
        first.setdefault(kind, x)
        if kind != "risk":
            first.setdefault("recent", x)
        if c.active(x):
            focus.setdefault(kind, x)
        for r in w.valid_replies(x.id):
            if not w.counts(r) or not c.current(r.id) or r.problem != x.problem:
                continue
            if latest is None or (r.at, r.id) > (latest[1].at, latest[1].id):
                latest = x, r
            # Only cite the scope that matches this row's actual verdict.
            if ((kind == "partial" and r.outcome == "scoped") or
                    (kind == "full" and r.outcome == "holds") or
                    (kind == "risk" and r.outcome in ("partly", "fails"))):
                old = checks.get(x.id)
                if old is None or (r.at, r.id) > (old.at, old.id):
                    checks[x.id] = r

    rows = []

    def add(kind, label, x, detail="", check=None):
        row = dict(kind=kind, label=label, id=x.id, title=x.name(), status=word(w.status(x.id)),
                   at=x.at, detail=excerpt(detail))
        if check:
            row["check"] = dict(id=check.id, at=check.at, verdict=word(w.result(check)),
                                note=excerpt(check_note(check)))
        rows.append(row)

    lead = next((first[k] for k in ("full", "partial", "unchecked") if k in first), None)
    if lead:
        add("finding", tr("研究结果", "Finding"), lead,
            c.excerpt(lead, "不确定之处") if not lead.get("moved_by") else "", checks.get(lead.id))
    if "risk" in first:
        x = first["risk"]
        reason = ""
        if w.withdrawn_evidence(x.id):
            reason = tr("有引用的依据已撤回。", "Cited evidence has been withdrawn.")
        elif w.shaken_at(x.id):
            reason = tr("需确认受影响的依据是否改变结论。", "Check whether the affected evidence changes the result.")
        add("risk", tr("分歧与复查", "Dispute or recheck"), x, reason, checks.get(x.id))
        affected = set(w.why_shaken(x.id))
        source = next((r for r in records if r.id in affected), None)
        if source:
            rows[-1]["evidence"] = dict(id=source.id, title=source.name(), status=word(w.status(source.id)))
    if "recent" in first and first["recent"] != lead:
        x = first["recent"]
        add("recent", tr("新报告的结果", "Recent finding"), x, c.excerpt(x, "不确定之处") if not x.get("moved_by") else "",
            checks.get(x.id))
    if latest and not any(r["id"] == latest[0].id for r in rows):
        add("check", tr("最近一次计入的核验", "Latest counted check"), latest[0], check=latest[1])
    if "attempt" in first:
        x = first["attempt"]
        add("attempt", tr("受阻尝试", "Inconclusive attempt"), x, c.text(x, "limit"))
    if "partial" in focus and not any(r["id"] == focus["partial"].id for r in rows):
        x = focus["partial"]
        add("partial", tr("部分核验", "Partial check"), x, check=checks.get(x.id))
    if "question" in first:
        x = first["question"]
        add("question", tr("开放问题", "Open question"), x, c.excerpt(x, "待解决"))

    n = sum(counts[k] for k in ("full", "partial", "unchecked", "risk"))
    if n:
        summary = tr(
            f"共 {n} 项研究结果。整项核验一致 {counts['full']} 项，部分核验相符 {counts['partial']} 项，"
            f"尚待核验 {counts['unchecked']} 项，有分歧或需复查 {counts['risk']} 项。",
            f"Research results ({n}) · Full agreement {counts['full']} · Partial checks in agreement {counts['partial']} · "
            f"Unchecked {counts['unchecked']} · Disputed or needing review {counts['risk']}.")
    else:
        summary = tr("目前还没有可比较的研究结果。", "No research results are available for comparison yet.")

    target = root
    step = tr("从研究目标中选一项可检验的判断，说明什么证据会推翻它。",
              "Choose one testable claim from the goals and specify what evidence would refute it.")
    for key, prompt in (
        ("risk", tr("复查有分歧的步骤或受影响的依据，说明结论是否改变。",
                    "Revisit the disputed step or affected evidence and report whether the conclusion changes.")),
        ("partial", tr("对照原文和局部核验，补查未覆盖的条件或对照。",
                       "Compare the source and partial check, then test an uncovered condition or control.")),
        ("unchecked", tr("独立检验一项尚待核验的结果，记录方法和适用范围。",
                         "Independently test an unchecked result and document the method and scope.")),
    ):
        if key in focus:
            target, step = focus[key], prompt
            break
    else:
        if "question" in first:
            target = first["question"]
            step = tr("为这个开放问题提出能区分不同解释的检验。", "Design a test that distinguishes explanations for this open question.")
        elif "attempt" in first and c.active(first["attempt"]):
            target = first["attempt"]
            step = tr("说明哪些新资料或条件能让这次尝试继续。", "Identify new data or conditions that would let this attempt proceed.")
        elif n:
            step = tr("对照已有结论的适用范围，寻找尚未覆盖的反例。", "Look for counterexamples outside the tested scope.")
    if not c.active(root):
        target = root
        step = tr("先核对课题状态和已有证据。", "Consult the topic status and existing evidence first.")

    goal = excerpt(c.excerpt(root, "研究目标") or c.excerpt(root, "背景") or c.excerpt(root, "待解决")) or root.name()
    data = dict(topic=topic, title=root.name(), at=c.updated(topic), goal=goal,
                counts={k: counts[k] for k in ("full", "partial", "unchecked", "risk", "attempts", "open")},
                rows=rows, focus=target.id, summary=summary, next=step)
    if topic == crystals.TOPIC:
        # Retain the original numeric API and its specific interpretation.
        deep = crystals.review(c)
        if deep:
            data.update(deep)
            data["focus"] = next((x.id for x in records if x.id == "crystal-bound"), root.id)
    return data
