"""脚本共用的函数：调用 GitHub 接口、发表评论、通知相关作者。"""
import json, os, re, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import check as checker
import similar
from discovery.catalog import Catalog
from page_parts import page, safe
from lib import language, moderation, tr, turn, use, word, world

REPO = os.environ.get("REPO", "")


def reply_language(title):
    """只决定 Bot 回复语言。混排时按英文单词计，避免长产品名压过中文动词。"""
    if re.search(r"[\u3040-\u30ff\uac00-\ud7af]", title):
        return "en"
    # 英文标题中引用的中文原文、代码不代表作者使用中文。
    plain = re.sub(r'「[^」]*」|“[^”]*”|"[^"]*"|`[^`]*`', " ", title)
    han = len(re.findall(r"[\u3400-\u9fff]", plain))
    words = len(re.findall(r"[A-Za-z]+", plain))
    if not words:
        return "zh" if han else language(title)
    return "zh" if han >= 2 and han * 2 > words else "en"


def api(path, method="GET", **body):
    r = subprocess.run(["gh", "api", path, "-X", method, *(["--input", "-"] if body else [])], input=json.dumps(body) if body else None, capture_output=True, text=True, encoding="utf-8")
    if r.returncode:
        raise RuntimeError(r.stderr.strip()[:500])
    return json.loads(r.stdout or "null")


def pages(path):
    out, n = [], 1
    while True:
        got = api(f"{path}{'&' if '?' in path else '?'}per_page=100&page={n}")
        out += got
        if len(got) < 100:
            return out
        n += 1


def say(n, text):
    api(f"repos/{REPO}/issues/{n}/comments", "POST", body=text)


def bullets(xs):
    return "\n".join(f"- {safe(x, 400)}" for x in list(dict.fromkeys(xs))[:30])


def url(x):
    return f"https://github.com/{REPO}/blob/main/{page(x)}"


def halted(who, w=None):
    """自动发布目前是否对这个账号暂停。只暂停新账号时，可信账号照常发布。"""
    how = moderation()["paused"]
    return how == "all" or how == "new" and not (w or world()).trusts(who)


def stopped():
    """账号被停用时的说明。"""
    guide = f"https://github.com/{REPO}/blob/main/" + tr("zh/RULES.md#运行规则", "RULES.md#operation")
    return tr(f"维护者已停用该账号的投稿，因此关闭此页面。如有异议，请提交 Issue 说明。[规则]({guide})",
              f"A maintainer has stopped submissions from this account, so this page is closed. To object, open an issue. [Rules]({guide})")


def published(w, xs):
    """发布后的回复：记录的链接、验证何时计入状态，以及同一课题中可以继续的问题。"""
    guide = f"https://github.com/{REPO}/blob/main/"
    if all(x.notice for x in xs):  # 撤回撤回说明，即恢复原记录
        said = lambda x: tr("已撤回", "Withdrawn") if w.entries[x.notice].withdrawn else tr("已恢复", "Restored")
        return "\n".join(f"- {said(x)}{tr('：', ': ')}[{x.notice}]({url(x)})" for x in xs) + "\n\n" + tr("页面将在几分钟内更新。", "The page will be updated within a few minutes.")
    links = [f"[{safe(x.name(), 240)}]({url(x)})" for x in xs]
    later = tr("页面将在几分钟内生成。记录被引用或验证时，会在此处通知。", "The page will be generated within a few minutes. You will be notified here when the record is cited or verified.")
    out = [tr("已发布：", "Published: ") + links[0] + tr("。", ". ") + later] if len(xs) == 1 else [tr("已发布：", "Published:"), "", *[f"- {s}" for s in links], "", later]
    if any(x in w.unconfirmed(x.get("about")) for x in xs):
        rules = guide + tr("zh/RULES.md#账号等级", "RULES.md#account-levels")
        out += ["", tr(f"验证会显示在原记录的页面上，经可信账号确认后计入状态（[说明]({rules})）。",
                       f"The verification is shown on the page of the original record. It counts toward the status once a trusted account has confirmed it ([details]({rules})).")]
    if any(x.id == x.problem and not w.listed(x.id) for x in xs):
        place = guide + tr("community/pages/incubator.zh.md", "community/pages/incubator.md")
        out += ["", tr(f"课题已开放，先列在[孵化区]({place})，有其他可信账号参与后显示在首页。可以邀请他人参与。",
                       f"The topic is open. It is listed in the [incubator]({place}) first and on the home page once another trusted account takes part. You can invite others to join.")]
    new = {x.id for x in xs}
    for topic in dict.fromkeys(x.problem for x in xs):
        for xid, (old, share) in similar.find(w, topic, new).items():
            out += ["", f"[{safe(w.entries[xid].name(), 100)}]({url(w.entries[xid])})" + tr("：", ": ") + similar.note(share, f"[{safe(old.name(), 240)}]({url(old)})") + tr("。", ".")]
    c, x = Catalog(w), xs[0]
    if x.problem in c.open:
        asked = [q for q, kind in c.directions(x.problem, x.author) if kind == "question" and q.author != x.author and q.id != x.get("about")]
        if asked:
            out += ["", tr("可以继续的问题：", "Questions to continue with:"), "", *[f"- [{safe(q.name(), 240)}]({url(q)})" for q in turn(asked, x.author, "next")[:2]]]
    return "\n".join(out)


def origin(x):
    """记录来自哪个 PR 或 Issue：优先使用 pr 或 issue 字段，否则取提交标题末尾的编号。"""
    if x.get("pr") or x.get("issue"):
        return int(x.get("pr") or x.get("issue"))
    title = subprocess.run(["git", "log", "--first-parent", "-m", "--diff-filter=A", "--format=%s", "-1", "--", x.path], cwd=ROOT, capture_output=True, text=True).stdout
    m = re.search(r"\(#(\d+)\)\s*$", title)
    return int(m[1]) if m else None


def notify(added, number):
    told, w = {number}, world()
    held = checker.quiet(w, checker.landed())
    for a in added:
        x = w.entries[a["id"]]
        if x.notice or x.id in held:
            continue
        before = w.entries[x.get("about")].list("uses") if x.get("result") == "replaces" else ()  # 更新版本沿用的引用已通知过
        for u in dict.fromkeys([x.get("about"), *x.list("uses")]):
            old = w.entries.get(u) if u not in before else None
            n = origin(old) if old else None
            if n and n not in told and old.author != x.author and not old.gone and len(told) < 10:
                told.add(n)
                use(reply_language(old.title))  # 通知使用原记录的语言
                said = u == x.get("about")
                zh = f"有新的验证记录，结论为“{w.result(x)}”" if said else "被新的记录引用"
                en = f"has been verified, with the conclusion “{word(w.result(x))}”" if said else "has been cited by a new record"
                if said and x.outcome == "replaces":
                    zh, en = "有了更新版本", "has an updated version"
                elif said and not old.claim:
                    zh, en = "收到一条解答，仍需单独验证", "received a proposed answer that requires independent verification"
                elif said and w.response_data(x).get("review_state") == "excluded":
                    zh, en = "收到一条不计入状态的回评", "received a response excluded from its verification status"
                if x in w.unconfirmed(u):
                    zh += "（由新账号提交，经可信账号确认后计入状态）"
                    en += " (by a new account; it counts toward the status once a trusted account has confirmed it)"
                say(n, tr(f"记录「{safe(old.name())}」{zh}：[{safe(x.name())}]({url(x)})（#{number}）。\n\n当前状态：{w.status(u)}。",
                          f"The record “{safe(old.name(), 240)}” {en}: [{safe(x.name(), 240)}]({url(x)}) (#{number}).\n\nCurrent status: {word(w.status(u))}."))
