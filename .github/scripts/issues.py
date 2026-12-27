"""为公开征集的问题创建 Issue，关联到上级问题，并在任意一层有新记录时更新。解答经他人验证或记录删除后关闭 Issue，长期问题不自动关闭。可以重复运行。

有人在 Issue 中说明正在研究该问题时，由 working.yml 用 --comment 运行，只更新“正在进行”的名单。"""
import hashlib, os, re, sys
from urllib.parse import quote
from common import REPO, api, pages, safe, say, url
import check as checker
import working
from lib import CONFIG, blocked, use, world
from submission import BOT, BOT_ID

LABEL = "help wanted"
# 记录隐藏或撤回后使用的标题
GONE = {"hidden": "Call for participation: hidden record / 已隐藏的记录", "withdrawn": "Call for participation: withdrawn record / 已撤回的记录"}
# 是否为长期问题 -> 关闭条件的说明
ENDS = {False: ("This issue closes automatically once a solution has been submitted and another account has verified it.",
                "提交的解答经另一个账号验证一致后，此 Issue 自动关闭。"),
        True: ("This is a long-term question. The issue stays open as results are added.",
               "这是长期问题，有新结果时此 Issue 不会自动关闭。")}


def seen(news):
    """已通知的记录的摘要，写在 Issue 正文中。没有变化时不再读取评论，因此问题增多时，对 GitHub 的请求不会随之增多。"""
    return f"\n\n<!-- 已通知 {hashlib.sha256(' '.join(e.id for e in news).encode()).hexdigest()[:16]} -->"


def reports(w, held=()):
    """需要通知的记录，以所属的征集问题分组。每条记录只通知一个 Issue：被解答的问题，或最近的上级问题。"""
    out = {}
    for e in sorted(w.entries.values(), key=lambda e: (e.at, e.id)):
        if e.get("call") != "yes" and not (e.gone or e.notice or e.id in held):
            out.setdefault(w.owner(e), []).append(e)
    return out


def comment(number, said):
    """number 号 Issue 有新的评论：更新“正在进行”的名单，并在 said 号评论上作出回应。"""
    w, i = world(), api(f"repos/{REPO}/issues/{number}")
    m = working.ENTRY.search(i.get("body") or "")
    if i["user"].get("id") != BOT_ID or not m:
        return print("不是公开征集的问题，跳过")
    comments = pages(f"repos/{REPO}/issues/{number}/comments")
    body = i["body"].replace("\r\n", "\n")
    new = working.write(body, working.current(comments, reports(w).get(w.latest(m[1]), ()), blocked()))
    if new != body:
        api(f"repos/{REPO}/issues/{number}", "PATCH", body=new)
    if any(str(c["id"]) == said and working.SAID.match((c["body"] or "").strip()) for c in comments):
        api(f"repos/{REPO}/issues/comments/{said}/reactions", "POST", content="eyes")


def main():
    w, known = world(), {}
    for i in pages(f"repos/{REPO}/issues?state=all&creator={quote(BOT)}"):
        if i["user"].get("id") != BOT_ID:
            continue
        m = working.ENTRY.search(i.get("body") or "")
        if m:
            known[m[1]] = i
    for xid, i in known.items():
        x = w.entries.get(xid)
        title = x and x.gone and GONE["hidden" if x.hidden else "withdrawn"]
        if title and i["title"] != title:
            api(f"repos/{REPO}/issues/{i['number']}", "PATCH", state="closed", title=title)
        elif xid not in w.entries and i["state"] == "open":  # 记录已被删除
            say(i["number"], "The record has been removed from the repository, so this issue is closed.\n\n对应的记录已从仓库中删除，关闭此 Issue。")
            api(f"repos/{REPO}/issues/{i['number']}", "PATCH", state="closed")
    for xid in [k for k in known if k in w.entries]:  # 问题更新后，沿用原来的 Issue
        new = w.latest(xid)
        if new != xid and new in w.calls and new not in known:
            known[new] = known.pop(xid)
    # 提问的账号后来受到数量限制时，已有的 Issue 保留
    calls = sorted((x for x in w.entries.values() if x.id in w.calls or x.get("call") == "yes" and x.id in known and not x.gone and w.latest(x.id) == x.id), key=lambda x: (len(w.chain(x.id)), x.at))
    news, days = reports(w, checker.quiet(w, checker.landed())), CONFIG["working_days"]
    for x in calls:
        names, links = {}, {}
        for lang in ("en", "zh"):
            use(lang)
            names[lang], links[lang] = safe(x.name(), 200), url(x)
        use("en")
        # 标题有翻译时同时显示两种语言；GitHub 限制标题为 256 个字符
        title = f"Call for participation: {' / '.join(dict.fromkeys(names.values()))}"[:250]
        body = (f"<!-- 条目 {x.id} -->\n[View the full record]({links['en']})\n\n"
                "This issue is for discussing the question. Subscribe to receive updates. Comments do not become records automatically.\n\n"
                f"Before starting, you can comment `/working` followed by your plan, which helps others avoid duplicate work. You are then listed below under “In progress” for {days} days, counted from your latest comment here. Others can still work on the question at the same time. To leave the list, comment `/stop`.\n\n"
                f"{ENDS[x.ongoing][0]}\n\n"
                f"To participate, send “Please contribute to the research at https://github.com/{REPO}. Work on record {x.id}.” to an AI assistant that can run commands, "
                f"or [submit a result through the web](https://github.com/{REPO}/issues/new?template=contribute.yml&entry={quote(x.id)}).\n\n---\n\n"
                f"[查看完整记录]({links['zh']})\n\n"
                "此 Issue 用于讨论该问题。订阅（Subscribe）后会收到进展通知。讨论内容不会自动成为研究记录。\n\n"
                f"开始研究前，可以评论 `/正在做` 并写明计划，避免重复工作。你会列入下方“正在进行”的名单，从你在此处的最近一次评论算起，{days} 天后自动失效。其他人仍可同时研究该问题。停止研究时，评论 `/停止`。\n\n"
                f"{ENDS[x.ongoing][1]}\n\n"
                f"参与方式：将“请参与 https://github.com/{REPO} 的研究，处理记录 {x.id}。”发送给能够运行命令的 AI 助手，"
                f"或[通过网页提交研究结果](https://github.com/{REPO}/issues/new?template=zh-contribute.yml&entry={quote(x.id)})。")
        got, new = news.get(x.id, []), []
        if x.id not in known:
            known[x.id] = api(f"repos/{REPO}/issues", "POST", title=title, body=body if got else body + seen(got), labels=[LABEL])
            up = next((known[u] for u in reversed(w.chain(x.id)[:-1]) if u in known), None)
            if up:
                try:
                    api(f"repos/{REPO}/issues/{up['number']}/sub_issues", "POST", sub_issue_id=known[x.id]["id"])
                except RuntimeError as e:  # GitHub 限制 8 层、每层 100 个，超出时不关联
                    print("未能关联上级 Issue：", e)
        i = known[x.id]
        n = i["number"]
        # 长期问题保持现状，维护者可以手动关闭。取消撤回或隐藏后重新打开
        state = i["state"] if x.ongoing and i["title"] not in GONE.values() else "closed" if w.mark(x.id) == "已解决" else "open"
        if seen(got).strip() not in (i["body"] or ""):
            same = [k["number"] for o, k in known.items() if o in w.entries and w.latest(o) == x.id]  # 包括各旧版问题的 Issue
            told = {m for k in same for c in pages(f"repos/{REPO}/issues/{k}/comments") if c["user"].get("id") == BOT_ID for m in re.findall(r"<!-- 记录 (\S+) -->", c["body"])}
            new = [e for e in got if e.id not in told]
        if new:
            say(n, "".join(f"<!-- 记录 {e.id} -->" for e in new[:20]) + "\nNew records / 新增记录：\n\n" + "\n".join(f"- [{safe(e.name(), 240)}]({url(e)}), {safe(e.get('by'), 40)}" for e in new[:20]))
        if len(new) <= 20:  # 其余的下次通知
            body += seen(got)
        rows = working.left(working.read(i["body"]), got)
        if (i["title"], (i["body"] or "").replace("\r\n", "\n"), i["state"]) != (title, working.write(body, rows), state):
            # 读取正文后名单可能已更新，写入前按评论重新计算
            rows = working.current(pages(f"repos/{REPO}/issues/{n}/comments"), got, blocked())
            api(f"repos/{REPO}/issues/{n}", "PATCH", title=title, body=working.write(body, rows), state=state, labels=[LABEL])


if __name__ == "__main__":
    comment(int(os.environ["NUMBER"]), os.environ["COMMENT"]) if "--comment" in sys.argv else main()
