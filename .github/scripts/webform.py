"""将网页提交的表单转换为研究记录，使用与 PR 相同的检查，通过后写入 main。

表单内容只作为文字处理，不会运行。作者固定为提交表单的 GitHub 账号。
"""
import hashlib, json, os, random, re, subprocess, sys, time
from http.client import HTTPException
from pathlib import Path, PurePosixPath
from urllib.parse import quote, unquote
from urllib.request import Request, urlopen
from common import REPO, ROOT, api, bullets, halted, notify, pages, published, say, stopped
import check as checker
import claims, hiding
from page_parts import safe
from lib import IMAGES, SECTIONS, World, blocked, code_lines, read_files, tr, use, word, world
from submission import BOT_ID, clock, delay

# 每种表单的栏目，中文和英文各一种，名称与 .github/ISSUE_TEMPLATE 中的文件一致。前两栏用于识别表单
TOPIC = [*checker.TOPIC_PARTS, "研究要求"]
PARTS = {"研究过程": "did", "依据": "proof", "不确定之处": "unsure", "待解决": "gap"}
RECORD = {"zh": PARTS, "en": {SECTIONS[k]: v for k, v in PARTS.items()}}
FORMS = {"zh": {"contribute": {"相关记录编号": "target", "提交类型": "how", "核验范围": "coverage", "未核内容": "unchecked", "具体分歧": "disagreement", "结论": "title", **RECORD["zh"], "使用的 AI": "ai"},
                "question": {"相关记录编号": "target", "问题": "title", "问题说明": "gap"},
                "update": {"相关记录编号": "target", "更新说明": "update", "标题": "title", **RECORD["zh"], "使用的 AI": "ai"},
                "withdraw": {"相关记录编号": "target", "撤回原因": "withdraw"},
                "topic": {"课题编号": "topic", "课题名称": "title", **{k: k for k in TOPIC}, "使用的 AI": "ai"}},
         "en": {"contribute": {"Record ID": "target", "Type of submission": "how", "Coverage": "coverage", "Unchecked items": "unchecked", "Discrepancy": "disagreement", "Conclusion": "title", **RECORD["en"], "AI used": "ai"},
                "question": {"Record ID": "target", "Question": "title", "Details": "gap"},
                "update": {"Record ID": "target", "What changed": "update", "Title": "title", **RECORD["en"], "AI used": "ai"},
                "withdraw": {"Record ID": "target", "Reason for withdrawal": "withdraw"},
                "topic": {"Topic ID": "topic", "Topic name": "title", **{SECTIONS[k]: k for k in TOPIC}, "AI used": "ai"}}}
HOW = {"后续研究的结果": "", "验证：结果一致": "holds", "验证：结果不一致": "fails", "验证：部分一致": "partly", "解决了该问题": "solved", "未得到结论的尝试": "attempt", "验证：无法判定": "inconclusive",
       "Result of follow-up research": "", "Verification: results agree": "holds", "Verification: results disagree": "fails", "Verification: results partly agree": "partly", "Problem solved": "solved", "Inconclusive attempt": "attempt", "Verification: inconclusive": "inconclusive"}
# 记录已有新版时，在编号后注明“旧版”，表示提交针对旧版
OLD = re.compile(r"\s*[（(]?\s*(?:旧版|old version)\s*[）)]?$", re.I)
QUEUED, MAX = "queued", 20  # 等待自动发布的表单使用的标签，以及每轮最多发布的数量
PUSHES = 6  # 多份表单同时发布时，推送会互相冲突，需要重试


def which(lines):
    """按前两栏识别表单：(语言, 栏目)。首行不是表单的第一栏时返回空。"""
    heads = [line[4:].strip() for line in lines if line.startswith("### ")]
    found = [(heads.index(second, 1), lang, fields) for lang, forms in FORMS.items() for fields in forms.values()
             for first, second in [list(fields)[:2]] if lines[0] == f"### {first}" and second in heads[1:]]
    return min(found, key=lambda f: f[0])[1:] if found else ("", {})


def read_form(body, title=""):
    """正式投稿首行是编号栏目。求助中即使贴了完整表单也跳过。"""
    lines = body.replace("\r\n", "\n").split("\n")
    lang, fields = which(lines)
    if not lang or title.lstrip().lower().startswith("[help]"):
        return {}
    use(lang)
    got, now = {}, None
    for line in lines:
        name = line[4:].strip() if line.startswith("### ") else None
        if name in fields and fields[name] not in got:
            now = fields[name]
            got[now] = []
        elif now:
            got[now].append(line)
    return {k: "" if (t := "\n".join(v).strip()) == "_No response_" else t for k, v in got.items()}


def one(text, n=200):
    """用于字段的单行内容：只取第一行，并去掉特殊符号。"""
    return re.sub(r"[\[\]#]", "", " ".join(text.strip().split("\n")[0].split()))[:n]


def para(text):
    """用于正文的内容：转义小标题，去掉注释，闭合未结束的代码块。代码中的 # 保持不变。"""
    lines, end = code_lines(re.sub(r"<!--|-->", "", text))
    lines = [line if code else re.sub(r"^(\s{0,3})(#+)", lambda m: m[1] + "＃" * len(m[2]), line) for line, code in lines]
    return "\n".join(lines + ([end] if end else [])).strip()


def write(head, title, parts):
    """一条记录的内容。head 为 [(字段, 值)]，parts 为 [(小节, 内容)]，空的小节不写入。"""
    text = "---\n" + "".join(f"{k}: {v}".rstrip() + "\n" for k, v in head) + f"---\n\n# {re.sub(r'^#+ *', '', ' '.join(title.split(chr(10))[0].split()))}\n"
    return text + "".join(f"\n## {word(k)}\n{v}\n" for k, v in parts if v.strip())


def to_topic(form, issue, w):
    """新课题。没有填写编号时，使用 Issue 的编号。返回值与 to_entry 相同。"""
    name = re.sub(r"[\s_]+", "-", one(form["topic"]).replace("`", "").strip().lower()) or f"topic-{issue['number']}"
    if not checker.CUSTOM_ID.fullmatch(name):
        return "", "", [checker.topic_id()]
    if name in w.entries or (ROOT / "problems" / name).exists():
        return "", "", [tr(f"课题编号 {name} 已存在，请更换", f"The topic ID {name} already exists. Choose another one")]
    login, uid = issue["user"]["login"], issue["user"]["id"]
    at = re.sub(r"[-:]", "", issue["created_at"])[:15].replace("T", "-")
    head = [("by", login), ("by_id", uid), ("ai", one(form.get("ai", "")) or tr("未说明", "not stated")), ("decided", "human"), ("at", at), ("from", ""), ("uses", "[]"), ("issue", issue["number"])]
    return f"problems/{name}/entries/{name}.md", write(head, form.get("title", ""), [(k, para(form.get(k, ""))) for k in TOPIC]), []


def to_entry(form, issue, w):
    """返回 (路径, 内容, 错误)。"""
    if "topic" in form:
        return to_topic(form, issue, w)
    given = one(form.get("target", "")).replace("`", "")
    target = OLD.sub("", given)
    if target not in w.entries:
        return "", "", [tr(f"“相关记录编号”中的“{target}”不存在。编号显示在记录页面的“参与”一节，也是页面网址的最后一段", f"The record “{target}” given in “Record ID” does not exist. The ID is shown under “Participate” on the page of the record, and is the last part of its address")]
    withdraw, update = "withdraw" in form, "update" in form
    question = not (withdraw or update or "how" in form)
    if "how" in form and form["how"] not in HOW:
        return "", "", [tr("“提交类型”需要从选项中选择", "Choose one of the options for “Type of submission”")]
    if "how" in form and not form.get("proof"):
        return "", "", [tr("“依据”未填写。如果还没有研究结果，请使用“提出问题”表单", "“Evidence” is empty. If there is no result yet, use the form “Ask a question”")]
    new = w.latest(target)
    if new != target and (update or given == target):
        if not question and not update:
            return "", "", [tr(f"记录 {target} 已有新版 {new}。请确认本次提交针对哪一版：针对新版时，将“相关记录编号”改为新版的编号；针对旧版时，在原编号后加上“旧版”", f"Record {target} has a newer version, {new}. Confirm which version this submission is about: for the new version, change “Record ID” to the new ID; for the old version, add “old version” after the current ID")]
        target = new
    x = w.entries[target]
    login, uid = issue["user"]["login"], issue["user"]["id"]
    at = re.sub(r"[-:]", "", issue["created_at"])[:15].replace("T", "-")
    path = f"problems/{x.problem}/entries/{at}-{login.lower()}-{issue['number'] % 65536:04x}.md"
    if withdraw:
        return path, hiding.withdrawal(x, para(form["withdraw"]), login, uid, at, issue=issue["number"]), []
    if update:
        return to_update(form, issue, w, x, path, at)
    how = "" if question else HOW[form["how"]]
    inconclusive = how == "attempt"
    if inconclusive:
        how = ""
    if how == "solved" and x.claim:
        return "", "", [tr("所选记录是研究结果，不是问题。请将“提交类型”改为“验证”或“后续研究的结果”", "The record is a result, not a question. Change “Type of submission” to one of the verifications or to “Result of follow-up research”")]
    if how in ("holds", "fails", "partly", "inconclusive") and not x.claim:
        return "", "", [tr("所选记录是问题，不是研究结果。请将“提交类型”改为“解决了该问题”或“后续研究的结果”", "The record is a question, not a result. Change “Type of submission” to “Problem solved” or “Result of follow-up research”")]
    fields = ("coverage", "unchecked", "disagreement")
    if not how or how == "solved":
        if any(form.get(k) for k in fields):
            return "", "", [tr("只有验证研究结果时才填写核验范围、未核内容和具体分歧",
                               "Leave coverage, unchecked items and discrepancy blank except for verification")]
    elif any(len(form.get(k, "")) > 500 or len(form.get(k, "").splitlines()) > 1 for k in fields):
        return "", "", [tr("核验字段每项限一行，最多 500 字", "Each verification field takes one line of up to 500 characters")]
    how = "holds" if how == "solved" else how
    up, uses = w.place(x.id, "about" if how else "from")
    head = [("by", login), ("by_id", uid), ("ai", one(form.get("ai", "")) or tr("未说明", "not stated")), ("decided", "human"), ("at", at), ("from", up), ("uses", f"[{', '.join(uses)}]")]
    if inconclusive:
        head.append(("kind", "未得到结论"))
    if how:
        head += [("about", x.id), ("result", how), ("redid", tr("见“研究过程”", "see “Method”"))]
        if x.claim:
            for key in fields:
                if value := one(form.get(key, ""), 500):
                    head.append((key, value))
    if question:
        head.append(("call", "yes"))
    if x.get("sign"):
        head.append(("sign", one(x.get("sign"), 20)))
    head.append(("issue", issue["number"]))
    parts = [("待解决", form.get("gap", ""))] if question else [("研究过程", form.get("did", "")), ("依据", form["proof"]), ("不确定之处", form.get("unsure") or tr("提交者未填写。", "Not filled in by the submitter.")), ("待解决", form.get("gap", ""))]
    return path, write(head, form.get("title", ""), [(k, para(v)) for k, v in parts]), []


def to_update(form, issue, w, x, path, at):
    """作者对记录 x 的更新，没有填写的部分沿用原文。返回值与 to_entry 相同。"""
    login, uid = issue["user"]["login"], issue["user"]["id"]
    if x.id == x.problem:
        return "", "", [tr("课题说明不能通过此表单更新。请提交 PR，由维护者审核", "A topic description cannot be updated with this form. Submit a PR, which a maintainer reviews")]
    if not w.may_replace(x.id, f"id:{uid}"):
        return "", "", [tr("只能更新自己发布的记录。结果与他人的记录不一致时，请使用“提交研究结果”表单", "You can only update your own records. If your results differ from another person’s record, use the form “Submit a result”")]
    given = {k: para(form.get(v, "")) for k, v in PARTS.items()}
    if not form.get("title") and not any(given.values()):
        return "", "", [tr("没有填写需要修改的内容。请至少填写“标题”或一个小节", "Nothing to change was filled in. Fill in “Title” or at least one section")]
    kept = [(k, x.get(k)) for k in ("kind", "call", "ongoing", "until", "sign", "paper", *(() if form.get("title") else ("title_zh", "title_en"))) if x.get(k)]
    if x.list("skips"):
        kept.append(("skips", f"[{', '.join(x.list('skips'))}]"))
    uses = [u for u in x.list("uses") if u in w.entries and not w.entries[u].hidden]
    head = [("by", login), ("by_id", uid), ("ai", one(form.get("ai", "")) or x.get("ai")), ("decided", "human"), ("at", at), ("from", x.get("from")), ("uses", f"[{', '.join(uses)}]"),
            *kept, ("about", x.id), ("result", "replaces"), ("redid", one(form["update"], 500)), ("issue", issue["number"])]
    parts = {**x.parts, **{k: v for k, v in given.items() if v}}
    return path, write(head, form.get("title") or x.title, parts.items()), []


# 拖入文本框的文件由 GitHub 保存，表单中只有链接。图片链接有 Markdown 和 HTML 两种写法
UPLOAD = r"https://github\.com/user-attachments/(?:assets/[0-9a-f-]{36}|files/\d+/[^\s()<>\[\]\"']+)"
UPLOADED = re.compile(rf"""<img\b[^<>]*?\bsrc="(?P<a>{UPLOAD})"[^<>]*>|!?\[(?P<label>[^\[\]\n]*)\]\((?P<b>{UPLOAD})\)|(?P<c>{UPLOAD})""")
SUFFIX = {"image/png": ".png", "image/jpeg": ".jpg", "image/gif": ".gif", "image/webp": ".webp", "image/svg+xml": ".svg", "video/mp4": ".mp4", "video/quicktime": ".mov"}


def download(url):
    """返回 (内容, 类型)。最多读取到附件的上限。"""
    with urlopen(Request(url, headers={"User-Agent": "OpenSciLang"}), timeout=60) as r:
        return r.read(checker.ATTACHED_BYTES + 1), r.headers.get_content_type()


def cite_method(head, data):
    """只补入格式有效的方法引用。解析错误、方法是否可用和算例签名由附件检查处理。"""
    try:
        ref = claims.loads(data).get("method", {}).get("ref")
    except ValueError:
        return head
    if not ref:
        return head

    def merge(m):
        uses = [x.strip() for x in m[1].split(",") if x.strip()]
        return f"uses: [{', '.join(dict.fromkeys([*uses, ref]))}]"

    return re.sub(r"(?m)^uses: \[([^\]\n]*)\]$", merge, head, count=1)


def take_files(path, text, got, fetch=download):
    """将表单中上传的文件保存为记录的附件，并把链接改为仓库内的位置。got 保存已下载的内容。返回 (正文, {路径: 内容}, 错误)。"""
    xid, folder = PurePosixPath(path).stem, path.replace("/entries/", "/files/")[:-3]
    names, files = {}, {}
    head, text = text.split("\n---\n", 1)  # 字段中的链接不处理
    head += "\n---\n"
    for m in UPLOADED.finditer(text):
        url = m["a"] or m["b"] or m["c"]
        if url in names:
            continue
        if sum(map(len, files.values())) > checker.ATTACHED_BYTES:
            break  # 已超过上限，由后续检查说明
        try:
            data, kind = got[url] = got.get(url) or fetch(url)
        except (OSError, HTTPException):
            return head + text, {}, [tr(f"附件 {url} 下载失败。请稍后编辑此 Issue 并保存，以重新检查；仍然失败时请重新上传文件", f"The attachment {url} could not be downloaded. Edit and save this issue later to run the check again. If it still fails, upload the file again")]
        tail = unquote(url.rsplit("/", 1)[1])
        if "/assets/" in url:
            name = f"file-{len(names) + 1}{SUFFIX.get(kind, '.bin')}"
        else:  # GitHub 会改动网址中的文件名，优先使用链接文字中的原名
            label = (m["label"] or "").strip()
            same = PurePosixPath(label).suffix.lower() == PurePosixPath(tail).suffix.lower() != ""
            name = re.sub(r"[\s\\/:*?\"<>|\x00-\x1f]+", "-", label if same else tail).strip("-. ")[-60:].lstrip("-. ")
            if not name or checker.bad_name(f"{folder}/{name}"):
                name = f"file-{len(names) + 1}{PurePosixPath(name).suffix}"
        stem, end, used, k = PurePosixPath(name).stem, PurePosixPath(name).suffix, [n.casefold() for n in names.values()], 2
        while name.casefold() in used:
            name, k = f"{stem}-{k}{end}", k + 1
        names[url] = name
        files[f"{folder}/{name}"] = data

    claim = f"{folder}/claim.json"
    if claim in files:
        head = cite_method(head, files[claim])

    def swap(m):
        name = names.get(m["a"] or m["b"] or m["c"])
        if not name:
            return m[0]
        return f"{'!' if PurePosixPath(name).suffix.lower() in IMAGES else ''}[{name}](../files/{xid}/{quote(name)})"
    return head + UPLOADED.sub(swap, text), files, []


def check_form(files, path, text, uploads, user):
    """记录和附件使用同一份表单内容，共同收集需要人工审核的事项。"""
    records = {path: text}
    errors, human, _, added = checker.entries(files, records, user["login"], ("issue",), author_id=user["id"])
    errors += checker.attachments({p: len(d) for p, d in uploads.items()}, uploads.get, records, human=human)[0]
    errors = [e.replace(checker.at(path, ""), "") for e in errors]
    human = [e.replace(checker.at(path, ""), "") for e in human]
    return errors, human, added


def git(*a):
    return subprocess.run(["git", *a], cwd=ROOT, check=True, capture_output=True, text=True).stdout


def digest(issue):
    return hashlib.sha256(f"{issue['title']}\n{issue.get('body') or ''}".replace("\r\n", "\n").encode()).hexdigest()[:16]


def close(n, reason):
    api(f"repos/{REPO}/issues/{n}", "PATCH", state="closed", state_reason=reason)


def enqueue(issue, text):
    """稍后由 handin.yml 发布。记下内容的摘要，之后只发布同一份内容。"""
    say(issue["number"], f"<!-- 排队 {digest(issue)} -->\n{text}")
    api(f"repos/{REPO}/issues/{issue['number']}/labels", "POST", labels=[QUEUED])


def unqueue(issue):
    if any(x["name"] == QUEUED for x in issue.get("labels") or []):
        api(f"repos/{REPO}/issues/{issue['number']}/labels/{QUEUED}", "DELETE")


def waits(who, w, recent, size=0):
    """暂时不能发布的原因，没有则为空。recent 为 24 小时内发布的记录，size 为附件的字节数。"""
    if halted(who, w):
        return delay()
    late = checker.quota(w, 1, who, recent, size)[1]
    return delay(clock(late)) if late else ""


def main():
    event = json.loads(Path(os.environ["GITHUB_EVENT_PATH"]).read_text(encoding="utf-8"))
    issue = event["issue"]
    form = read_form(issue.get("body") or "", issue["title"])
    if not form:
        return print("不是研究记录表单，跳过")
    user = issue["user"]
    if (user["type"] != "User" or type(user.get("id")) is not int or user["id"] <= 0
            or event["sender"].get("id") != user["id"]):
        return print("只处理提交者本人的填写和修改")
    take(issue)


def resume():
    """发布排队的表单，先提交的先处理。由 handin.yml 运行。"""
    done, now = 0, None
    for issue in pages(f"repos/{REPO}/issues?state=open&labels={QUEUED}&sort=created&direction=asc"):
        n, who = issue["number"], f"id:{issue['user'].get('id')}"
        if issue.get("pull_request"):
            continue
        now = now or (World(read_files()), checker.landed())
        if who not in blocked() and waits(who, *now):
            continue
        if done >= MAX:
            break
        done += 1
        try:
            use("zh" if re.match(r"### [\u3400-\u9fff]", issue.get("body") or "") else "en")
            marks = [m for c in pages(f"repos/{REPO}/issues/{n}/comments") if c["user"].get("id") == BOT_ID
                     for m in re.findall(r"<!-- 排队 (\w+) -->", c.get("body") or "")]
            if marks[-1:] == [digest(issue)]:
                take(issue, queued=True)
            elif marks:  # 只发布提交者本人保存过的内容
                unqueue(issue)
                say(n, tr("内容在排队期间有改动，未自动发布。请提交者编辑并保存此 Issue，以重新检查。", "The content changed while waiting, so it was not published. The author can edit and save this issue to run the check again."))
        except (RuntimeError, OSError, subprocess.CalledProcessError) as e:
            print(f"::warning::表单 #{n} 未能发布：{type(e).__name__}")
        now = None


def take(issue, queued=False):
    """检查一份表单，通过后写入 main。queued 表示已检查过，正在排队等待发布。"""
    n, user, got = issue["number"], issue["user"], {}
    form = read_form(issue.get("body") or "", issue["title"])
    for attempt in range(PUSHES):
        time.sleep(random.uniform(0, 3 * attempt))
        git("fetch", "-q", "origin", "main")
        git("reset", "-q", "--hard", "origin/main")
        if f"id:{user['id']}" in blocked():
            unqueue(issue)
            say(n, stopped())
            return close(n, "not_planned")
        files = read_files()
        w = World(files)
        if any(x.get("issue") == str(n) for x in w.entries.values()):
            return print("该表单已处理")
        path, text, errors = to_entry(form, issue, w)
        human, uploads = [], {}
        if not errors:
            text, uploads, errors = take_files(path, text, got)
        if not errors:
            errors, human, added = check_form(files, path, text, uploads, user)
        if errors or human:
            unqueue(issue)
        if errors and "topic" in form:  # 只有初步想法时，先在 Issue 中讨论
            return say(n, tr(f"**课题尚未开放。** 可以先在这里讨论。编辑此 Issue 并补充或修改以下内容，保存后课题会自动开放：\n\n{bullets(errors)}", f"**The topic is not open yet.** You can discuss it here first. Edit this issue to add or change the following, and the topic opens automatically when you save:\n\n{bullets(errors)}"))
        if errors:
            say(n, tr(f"**检查未通过。请编辑此 Issue 并修改以下内容，保存后会自动重新检查：**\n\n{bullets(errors)}", f"**The check failed. Edit this issue to fix the following. It is checked again when you save:**\n\n{bullets(errors)}"))
            if queued:
                return
            sys.exit(1)
        if human:
            return say(n, tr(f"**检查未发现错误，以下情况需要维护者审核：**\n\n{bullets(human)}", f"**The check found no errors. The following requires review by a maintainer:**\n\n{bullets(human)}"))
        wait = waits(f"id:{user['id']}", w, checker.landed(), sum(map(len, uploads.values())))
        if wait:
            return None if queued else enqueue(issue, wait)
        (ROOT / path).parent.mkdir(parents=True, exist_ok=True)  # 新课题还没有目录
        (ROOT / path).write_text(text, encoding="utf-8")
        for p, data in uploads.items():
            (ROOT / p).parent.mkdir(parents=True, exist_ok=True)
            (ROOT / p).write_bytes(data)
        git("add", "-f", "--", path, *uploads)
        u = issue["user"]
        title = safe(world().entries[added[0]["id"]].title, 100)
        git("commit", "-q", f"--author={u['login']} <{u['id']}+{u['login']}@users.noreply.github.com>", "-m", f"{title} (#{n})")
        if subprocess.run(["git", "push", "-q", "origin", "HEAD:main"], cwd=ROOT).returncode == 0:
            break
    else:
        return None if queued else enqueue(issue, tr("**检查已通过。** 当前提交较多，稍后自动发布，无需重新提交。", "**The check passed.** Many submissions are arriving at the moment. This one is published automatically soon. There is no need to submit it again."))
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as f:
        f.write("published=true\n")
    unqueue(issue)
    w = world()
    say(n, published(w, [w.entries[added[0]["id"]]]))
    close(n, "completed")
    notify(added, n)


if __name__ == "__main__":
    resume() if "--queued" in sys.argv else main()
