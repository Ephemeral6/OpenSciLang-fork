"""维护者暂停或恢复自动发布、停用或恢复账号的投稿、隐藏或恢复记录。由 moderate.yml 运行。
暂停状态和停用名单写入 moderation.json，投稿检查和状态计算从中读取。隐藏和恢复直接修改记录，原内容保留在 Git 历史中。"""
import json, os, re, subprocess, sys
from datetime import datetime, timezone
from common import ROOT, api
import hiding
from lib import REASONS, archived, moderation, world

PAUSES = {"pause-new": "new", "pause-all": "all", "resume": ""}
RECORDS = {"hide": "隐藏", "restore": "恢复"}


def git(*a, check=True):
    return subprocess.run(["git", *a], cwd=ROOT, check=check).returncode


def find(account, known):
    """账号可以是用户名或数字 ID，返回 (ID, 用户名)。已在名单中的账号直接取自名单，账号改名或注销后仍能恢复。"""
    name = account.strip().lstrip("@")
    for uid, x in known.items():
        if name == uid or name.lower() == x["login"].lower():
            return uid, x["login"]
    if not re.fullmatch(r"[A-Za-z0-9-]{1,39}(\[bot\])?", name):
        sys.exit("请填写 GitHub 用户名或数字 ID。Enter a GitHub login or numeric ID.")
    user = api(f"user/{name}" if name.isdecimal() else f"users/{name}")
    return str(user["id"]), user["login"]


def change(data, action, account="", reason="", now=None):
    """修改 data，返回对改动的说明。"""
    if action in PAUSES:
        data["paused"] = PAUSES[action]
        return {"new": "暂停新账号的自动发布", "all": "暂停全部自动发布", "": "恢复自动发布"}[data["paused"]]
    uid, login = find(account, data["blocked"])
    if action == "block":
        reason = re.sub(r"\s+", " ", reason).strip()[:200]
        if not reason:
            sys.exit("请填写原因，原因会公开显示。A reason is required and is shown publicly.")
        data["blocked"][uid] = {"login": login, "at": f"{now or datetime.now(timezone.utc):%Y-%m-%d}", "reason": reason}
        return f"停用账号 {login} 的投稿"
    if data["blocked"].pop(uid, None) is None:
        sys.exit("该账号没有被停用。This account is not blocked.")
    return f"恢复账号 {login} 的投稿"


def chosen(w, action, account, records, known):
    """要隐藏或恢复的记录。填写编号时为这些记录，填写账号时为该账号的记录。"""
    ids = list(dict.fromkeys(re.findall(r"[^\s,，、;；]+", records)))
    if bool(ids) == bool(account.strip()):
        sys.exit("请填写账号或记录编号，两者选一。Enter either an account or record IDs.")
    if ids:
        lost = [i for i in ids if i not in w.entries]
        if lost:
            sys.exit(f"没有这些记录 / Unknown records: {', '.join(lost)[:500]}")
        got = [w.entries[i] for i in ids]
        if action == "hide" and any(x.id == x.problem and w.reviewed(x.id) for x in got):
            sys.exit("不能隐藏经维护者审核的课题。A topic reviewed by maintainers cannot be hidden.")
        return [x for x in got if bool(x.hidden) == (action == "restore")]
    who = f"id:{find(account, known)[0]}"
    got = [x for x in w.entries.values() if x.author == who and not x.get("moved_by") and not archived(x.problem)]
    if action == "restore":  # 涉及隐私的内容只能按编号恢复
        return [x for x in got if x.hidden and x.hidden != REASONS["privacy"]]
    if w.trusts(who):
        sys.exit("可信账号的记录请按编号隐藏，或先停用该账号。Hide records of a trusted account by ID, or block the account first.")
    # 有他人参与的课题同样按编号处理
    return [x for x in got if not x.hidden and not (x.id == x.problem and (w.reviewed(x.id) or w.guests.get(x.id)))]


def cover(w, action, account="", records="", reason="", known=(), now=None):
    """隐藏或恢复记录，返回处理过的编号。"""
    reason = REASONS.get(reason.strip(), reason.strip())
    if action == "hide" and reason not in REASONS.values():
        sys.exit(f"原因只能是 / The reason must be one of: {', '.join(f'{zh} ({en})' for en, zh in REASONS.items())}")
    at = f"{now or datetime.now(timezone.utc):%Y%m%d-%H%M%S}"
    done = []
    for x in chosen(w, action, account, records, dict(known)):
        if action == "hide":
            hiding.conceal(x, reason, at)
        elif not hiding.restore(x):
            print(f"::warning::没有找到 {x.id} 隐藏之前的内容")
            continue
        done.append(x.id)
    return done


def main():
    action, account, reason, records = (os.environ.get(k, "") for k in ("ACTION", "ACCOUNT", "REASON", "RECORDS"))
    for _ in range(5):
        git("fetch", "-q", "origin", "main")
        git("reset", "-q", "--hard", "origin/main")
        data, done = moderation(), []
        if action in RECORDS:
            done = cover(world(), action, account, records, reason, data["blocked"])
            what = f"{RECORDS[action]} {len(done)} 条记录"
            git("add", "-A", "--", "problems")
        else:
            what = change(data, action, account, reason)
            (ROOT / "moderation.json").write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            git("add", "moderation.json")
        if git("diff", "--cached", "--quiet", check=False) == 0:
            return print("没有变化")
        git("commit", "-q", "-m", f"{what}（{os.environ.get('GITHUB_ACTOR', '')}）", *(["-m", "\n".join(done[:200])] if done else []))
        if git("push", "-q", "origin", "HEAD:main", check=False) == 0:
            return print(what, *done, sep="\n")
    sys.exit("推送失败，请重新运行")


if __name__ == "__main__":
    main()
