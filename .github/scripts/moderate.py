"""维护者暂停或恢复自动发布、停用或恢复账号的投稿。由 moderate.yml 运行，结果写入 moderation.json，投稿检查和状态计算从中读取。"""
import json, os, re, subprocess, sys
from datetime import datetime, timezone
from common import ROOT, api
from lib import moderation

PAUSES = {"pause-new": "new", "pause-all": "all", "resume": ""}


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


def main():
    for _ in range(5):
        git("fetch", "-q", "origin", "main")
        git("reset", "-q", "--hard", "origin/main")
        data = moderation()
        what = change(data, os.environ["ACTION"], os.environ.get("ACCOUNT", ""), os.environ.get("REASON", ""))
        (ROOT / "moderation.json").write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        git("add", "moderation.json")
        if git("diff", "--cached", "--quiet", check=False) == 0:
            return print("没有变化")
        git("commit", "-q", "-m", f"{what}（{os.environ.get('GITHUB_ACTOR', '')}）")
        if git("push", "-q", "origin", "HEAD:main", check=False) == 0:
            return print(what)
    sys.exit("推送失败，请重新运行")


if __name__ == "__main__":
    main()
