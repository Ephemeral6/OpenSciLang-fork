"""投稿检查与 hub.py result 共用的提交状态、评论格式。"""
import re
from datetime import datetime, timezone
from lib import tr


NAME = "Submission check"
NAMES = {NAME, "自动检查"}
BOT = "github-actions[bot]"
BOT_ID = 41898282
CLOSED = "Closed without merging / 已关闭，未合并"
MERGE_DENIED = "Checks passed, merge denied (403). Maintainer needed / 投稿检查通过，机器人合并权限不足，需维护者处理"
WORKFLOW_DIFF = "Checks passed, merge denied (403). Workflows differ / 投稿检查通过，合并权限不足，工作流版本不同"

PAUSED = "Publishing is paused, continues automatically / 自动发布已暂停，恢复后自动继续"
LATE = "Daily limit reached, continues automatically after {} UTC / 已达 24 小时条数上限，届时自动继续"


def clock(when):
    return f"{datetime.fromtimestamp(when, timezone.utc):%Y-%m-%d %H:%M}"


def queued(description):
    """检查已通过、等待自动发布的投稿。返回可以发布的时间，暂停时为空字符串；不在排队时返回 None。"""
    if description == PAUSED:
        return ""
    m = re.fullmatch(re.escape(LATE).replace(r"\{\}", r"(\d{4}-\d{2}-\d{2} \d{2}:\d{2})"), description or "")
    return m[1] if m else None


def delay(until=""):
    """暂时不能发布的说明。until 为可以发布的时间，空表示自动发布已暂停。"""
    if until:
        return tr(f"**检查已通过。** 该账号 24 小时内发布的记录已达上限，将在 {until}（UTC）之后自动发布，无需重新提交。",
                  f"**The check passed.** This account has reached its limit for 24 hours. The submission is published automatically after {until} UTC. There is no need to submit it again.")
    return tr("**检查已通过，自动发布目前暂停。** 恢复后会自动发布，无需重新提交。",
              "**The check passed. Automatic publication is currently paused.** The submission is published automatically once it resumes. There is no need to submit it again.")


def merge_guidance(repo, number, sha, description):
    """PR 评论与本地结果使用相同的指引。单凭 403 不能判断工作流是否过期。"""
    text = tr("**投稿检查已通过。GitHub 拒绝机器人自动合并（HTTP 403）。** 无需修改研究内容。"
              "维护者可以审核后手动合并，重复检查无法改变权限。",
              "**Submission checks passed. GitHub denied the bot permission to merge (HTTP 403).** "
              "The research needs no changes for this error. A maintainer can review and merge. Retrying cannot change permissions.")
    if description != WORKFLOW_DIFF:
        return text
    guide = f"https://github.com/{repo}/blob/main/"
    steps = tr(
        f"工作流版本与 main 不同，可能影响自动合并。若你用项目工具投稿，可让原投稿助手按以下步骤更新 PR #{number}。",
        f"The workflow files differ from main, which may prevent automatic merging. If you submitted with the project tools, "
        f"you or your original assistant can update PR #{number} as follows.")
    check = tr(
        f"回到最初投稿的本地仓库和分支。用 `git status` 确认工作区干净，用 `git rev-parse HEAD` 确认本地提交与 PR 最新提交均为 `{sha}`。",
        f"On the original submission branch, check that `git status` is clean and that `git rev-parse HEAD` and the latest PR commit both equal `{sha}`.")
    sync = tr(
        "逐条运行 `git fetch upstream main`、`git rebase upstream/main`，再运行 `python3 tools/hub.py check`。确认变基后投稿文件未变。",
        "Run `git fetch upstream main`, then `git rebase upstream/main`, then `python3 tools/hub.py check`. Confirm the rebase preserved your files.")
    update = tr(
        "仅在以上检查均通过后运行 `python3 tools/hub.py submit` 更新原 PR。Windows 也可用 `python`。新提交会自动触发检查。",
        "Only after all checks pass, run `python3 tools/hub.py submit` to update the same PR. On Windows you can use `python`. The new commit triggers a check.")
    stop = tr(
        f"任一步不符或失败就停下。变基冲突时用 `git rebase --abort` 恢复，交给维护者处理。[同步说明]({guide}zh/CONTRIBUTING.md#自动合并遇到-403)",
        f"Stop on any mismatch or error. For a rebase conflict, run `git rebase --abort` and ask a maintainer for help. "
        f"[Sync guide]({guide}CONTRIBUTING.md#merge-denied-with-403)")
    return f"{text}\n\n{steps}\n\n1. {check}\n2. {sync}\n3. {update}\n\n{stop}"


def checks(statuses):
    """GitHub 按从新到旧的顺序返回状态。只认本项目 Bot 写入的检查。"""
    return [s for s in statuses if s["context"] in NAMES and (s.get("creator") or {}).get("id") == BOT_ID]


def for_pr(statuses, pr):
    """同一 SHA 可用于多个 PR。没有链接的旧状态只在 PR 的存续时间内有效。"""
    def belongs(s):
        if s.get("target_url"):
            return s["target_url"] == pr.get("html_url")
        at = s.get("created_at")
        return not at or (pr.get("created_at", "") <= at and (not pr.get("closed_at") or at <= pr["closed_at"]))
    return [s for s in statuses if belongs(s)]


def message(sha, state, text):
    return f"<!-- 自动检查 {sha} {state} -->\n**`{sha[:10]}`** {text}"


def latest_message(comments, sha, state):
    """没有标明版本的旧评论无法判断归属，不能用来指导用户修改新提交。"""
    marker = f"<!-- 自动检查 {sha} {state} -->"
    for c in reversed(comments):
        if c["user"].get("id") == BOT_ID and (c.get("body") or "").startswith(marker):
            return c["body"][len(marker):].strip()
    return ""
