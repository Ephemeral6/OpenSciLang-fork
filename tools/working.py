"""公开征集的问题下“正在进行”的名单：谁在研究，计划是什么，何时自动失效。

参与者在问题的 Issue 中评论 /working 和计划。名单由 .github/scripts/issues.py 写入 Issue 正文，hub.py 从正文读取。
名单只供参考，不限制其他人研究同一问题。"""
import json, re
from datetime import datetime, timedelta, timezone
from lib import CONFIG
from page_parts import plain

ENTRY = re.compile(r"<!-- 条目 (\S+) -->")  # Issue 正文中对应的记录编号
SAID = re.compile(r"/(?:(working(?![\w-])|正在做)|(stop(?![\w-])|停止))[\s:：]*(.*)", re.I | re.S | re.A)
LIST = re.compile(r"\n*---\n+\*\*In progress / 正在进行\*\*\n.*?<!-- 正在进行 (\[.*?\]) -->", re.S)
MOST = 20  # 正文长度有限，只列出最近的


def clock(at=None, days=0):
    """GitHub 使用的时间格式，可以直接比较先后。"""
    t = datetime.strptime(at, "%Y-%m-%dT%H:%M:%SZ") if at else datetime.now(timezone.utc)
    return f"{t + timedelta(days=days):%Y-%m-%dT%H:%M:%SZ}"


def current(comments, records=(), stopped=(), now=None):
    """按评论的先后计算名单。/working 开始，/stop 结束，到期前本人的其他评论使期限顺延，发布结果后结束。
    records 为这个问题之下的记录，stopped 为停用的账号。"""
    out = {}
    for c in comments:
        user, m = c.get("user") or {}, SAID.match((c.get("body") or "").strip())
        who = f"id:{user.get('id')}"
        if user.get("type") != "User" or who in stopped:
            continue
        row = out.pop(who, None)
        if m and m[1]:
            row = dict(id=who, by=user["login"], plan=plain(m[3], 200), at=c["created_at"])
        elif m or not row or c["created_at"] > row["until"]:
            continue
        out[who] = dict(row, until=clock(c["created_at"], CONFIG["working_days"]))
    return left(out.values(), records, now)[-MOST:]


def left(rows, records=(), now=None):
    """去掉已到期的，以及声明之后已发布结果的。"""
    now = now or clock()
    done = lambda r: any(e.author == r["id"] and e.at > re.sub(r"[-:Z]", "", r["at"]).replace("T", "-") for e in records)
    return [r for r in rows if r["until"] > now and not done(r)]


def read(body):
    """Issue 正文中的名单，可能包含刚到期的，用 left 去掉。"""
    m = LIST.search((body or "").replace("\r\n", "\n"))
    try:
        return json.loads(m[1]) if m else []
    except ValueError:  # 正文被手动改动
        return []


def write(body, rows):
    """将名单写入正文，替换原有的名单。"""
    body = LIST.sub("", (body or "").replace("\r\n", "\n"))
    if not rows:
        return body
    lines = [f"- {r['by']} (until {r['until'][:10]} / 至 {r['until'][:10]})" + (f": {r['plan']}" if r["plan"] else "") for r in rows]
    return f"{body}\n\n---\n\n**In progress / 正在进行**\n\n" + "\n".join(lines) + f"\n\n<!-- 正在进行 {json.dumps(rows, ensure_ascii=False)} -->"
