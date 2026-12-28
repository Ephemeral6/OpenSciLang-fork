"""检查开放的 PR，把每次结果绑定到实际检查的提交。只在主仓库运行。"""
import os, re, subprocess, sys, time
from collections import Counter
from functools import lru_cache
from common import REPO, ROOT, api, halted, pages, reply_language, say, stopped
from lib import blocked, tr, use, world
from submission import CLOSED, LATE, MERGE_DENIED, PAUSED, WORKFLOW_DIFF, NAME, checks, clock, for_pr, merge_guidance, message, queued

MAX, ATTEMPTS = 30, 3
EACH = 50  # 每个账号同时排队的 PR 数量，不含草稿和已有终态的投稿
RETRY_PR = os.environ.get("RETRY_PR", "")
COMMENT_AT = os.environ.get("COMMENT_AT", "")
PASSED = ("success", "Passed and merged / 检查通过，已合并")
FAILED = ("failure", "Failed, see comments / 检查未通过，详见评论")
HUMAN = ("pending", "Needs maintainer review / 需要维护者审核")
DENIED = ("pending", MERGE_DENIED)
STALE = ("skip", "")
LATEST = """query($owner: String!, $name: String!, $after: String) {
  repository(owner: $owner, name: $name) {
    issues(labels: ["queued"], states: OPEN) { totalCount }
    pullRequests(states: OPEN, baseRefName: "main", first: 100, after: $after) {
      pageInfo { hasNextPage endCursor }
      nodes { number url commits(last: 1) { nodes { commit { oid status { contexts {
        context state description targetUrl createdAt creator { ... on Bot { databaseId } } } } } } } }
    }
  }
}"""


RESULTS = {}  # 本轮开始时的检查结果，见 latest


def output(name):
    """告诉 handin.yml 需要运行后续步骤。"""
    with open(os.environ["GITHUB_OUTPUT"], "a", encoding="utf-8") as f:
        f.write(f"{name}=true\n")


def history(sha):
    return checks(pages(f"repos/{REPO}/commits/{sha}/statuses"))


def latest():
    """一次取得所有开放 PR 的最新检查结果：{(编号, 提交): 状态}，格式与 REST 接口相同。GitHub 限制每小时的请求次数，不能逐个 PR 查询。
    同时查看有没有排队等待发布的网页表单。"""
    found, more, forms = {}, {"hasNextPage": True, "endCursor": None}, 0
    try:
        owner, name = REPO.split("/")
        while more["hasNextPage"]:
            got = api("graphql", "POST", query=LATEST, variables={"owner": owner, "name": name, "after": more["endCursor"]})["data"]["repository"]
            forms, got = got["issues"]["totalCount"], got["pullRequests"]
            more = got["pageInfo"]
            for p in got["nodes"]:
                for commit in (x["commit"] for x in p["commits"]["nodes"]):
                    said = [{"context": s["context"], "state": s["state"].lower(), "description": s["description"], "target_url": s["targetUrl"], "created_at": s["createdAt"], "creator": {"id": (s["creator"] or {}).get("databaseId")}}
                            for s in (commit["status"] or {}).get("contexts", [])]
                    found.update({(p["number"], commit["oid"]): s for s in checks(said) if s["context"] == NAME and s["target_url"] == p["url"]})
    except (RuntimeError, LookupError, TypeError, ValueError) as e:
        print(f"::warning::无法一次取得所有检查结果，改为逐个查询：{type(e).__name__}")
    if forms:
        output("forms")
    return found


def prior_checks(pr):
    """已有结论的提交只需要最新结果。其余的查询完整记录，用来计算连续中断的次数。"""
    s = RESULTS.get((pr["number"], pr["head"]["sha"]))
    return [s] if s and s["state"] in ("success", "failure", "pending") else for_pr(history(pr["head"]["sha"]), pr)


def record(sha, state, description, *, number):
    api(f"repos/{REPO}/statuses/{sha}", "POST", state=state, context=NAME, description=description,
        target_url=f"https://github.com/{REPO}/pull/{number}")


def pull(number):
    return api(f"repos/{REPO}/pulls/{int(number)}")


def retry_count(prior, requested):
    """返回此前连续中断的次数。None 表示无需检查，人工审核不能用评论跳过。"""
    if not prior or prior[0].get("description") == CLOSED:
        return 0
    state = prior[0]["state"]
    if state == "failure":
        return 0 if requested else None
    if state != "error":
        return None
    count = 0
    for s in prior:
        if s["state"] != "error":
            break
        count += 1
    return count if count < ATTEMPTS or requested else None


def git(*a):
    return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True, timeout=60)


def look(pr):
    """每个 PR 在独立进程中检查，不检出 PR 的代码。"""
    n, sha = pr["number"], pr["head"]["sha"]
    # 上一个 PR 可能已经在远端合并，但响应超时或本地同步中断。
    # 未能更新主分支时，不允许用旧的记录集合检查下一个 PR。
    if git("pull", "-q", "--ff-only", "origin", "main").returncode:
        return None
    if git("fetch", "-q", "--no-recurse-submodules", "origin", f"refs/pull/{int(n)}/head").returncode:
        return None
    fetched = git("rev-parse", "FETCH_HEAD")
    if fetched.returncode:
        return None
    if fetched.stdout.strip() != sha:
        return STALE
    env = {**os.environ, "PR": str(n), "HEAD_SHA": sha, "QUEUED": "1" if pr.get("queued") else ""}
    r = subprocess.run([sys.executable, ".github/scripts/handin.py"], cwd=ROOT, env=env, timeout=300, stdout=subprocess.PIPE, encoding="utf-8")
    print(r.stdout, end="", flush=True)
    if r.returncode == 8:  # 最后一行是可以发布的时间
        return "pending", LATE.format(clock(int(r.stdout.split()[-1])))
    return {0: PASSED, 3: FAILED, 4: HUMAN, 5: STALE, 6: DENIED, 7: ("pending", PAUSED)}.get(r.returncode)


@lru_cache(maxsize=1)
def records():
    """本轮开始时的记录，用来判断排队的投稿是否值得重查。能否发布由 handin.py 按最新记录决定。"""
    return world()


def ready(pr, until):
    """排队的投稿现在是否可以重查。until 为可以发布的时间，暂停时为空。"""
    return until <= clock(time.time()) if until else not halted(f"id:{pr['user'].get('id')}", records())


def turn_away(pr, told):
    """关闭已停用账号的投稿。同一账号每轮只说明一次。"""
    if pr["user"]["id"] not in told:
        told.add(pr["user"]["id"])
        use(reply_language(pr["title"]))
        say(pr["number"], stopped())
    api(f"repos/{REPO}/pulls/{pr['number']}", "PATCH", state="closed")


def merge_denied(n, sha):
    """给当前版本留下明确的处理方式。评论或差异查询失败也不应再次尝试合并。"""
    print(f"::warning::PR #{n} 投稿检查通过，GitHub 拒绝机器人合并（HTTP 403），请维护者审核合并")
    try:
        workflows_changed = git("diff", "--quiet", "--no-ext-diff", "--no-textconv", "HEAD", sha,
                                "--", ".github/workflows").returncode == 1
    except (OSError, subprocess.TimeoutExpired):
        workflows_changed = False
    description = WORKFLOW_DIFF if workflows_changed else MERGE_DENIED
    text = merge_guidance(REPO, n, sha, description)
    try:
        say(n, message(sha, "pending", text))
    except (RuntimeError, OSError, subprocess.TimeoutExpired):
        print(f"::warning::PR #{n} 无法发布合并权限提示，仍将写入等待维护者的状态")
    return "pending", description


def interrupted(pr, count, *, denied=False, requested=False):
    """异常可能发生在合并之后。先确认实际状态，再决定是否需要重试。"""
    n, sha = pr["number"], pr["head"]["sha"]
    current = pull(n)
    if current["head"]["sha"] != sha:
        return STALE
    if current.get("merged"):
        return PASSED
    if current["state"] != "open" or current["draft"] or current["base"]["ref"] != "main":
        return STALE
    use(reply_language(current["title"]))
    if denied:
        return merge_denied(n, sha)
    if count < ATTEMPTS:
        text = tr("检查或合并中断，下次扫描会自动重试。无需重新提交。",
                  "The check or merge was interrupted. The next scan will retry automatically.")
        desc = "Interrupted, will retry / 检查中断，将自动重试"
    else:
        text = tr("检查或合并多次中断，已停止自动重试。请检查合并冲突或联系维护者。如需重查，请在此单独发送 `/retry`。",
                  "Automatic retries stopped. Check for merge conflicts or contact a maintainer. To retry, post `/retry` here on its own.")
        desc = "Interrupted, use /retry / 检查中断，可用 /retry 重查"
    if requested and count > ATTEMPTS:
        text = tr("已按请求重新检查，检查或合并仍然中断。自动重试已停止，请联系维护者查看本次运行日志。无需重新投稿。",
                  "The requested retry ran, but the check or merge was interrupted again. Automatic retries have stopped. "
                  "Ask a maintainer to inspect the run log. No need to resubmit.")
        run_id = os.environ.get("GITHUB_RUN_ID", "")
        if run_id.isdecimal():
            text += "\n\n[" + tr("本次运行日志", "Run log") + f"](https://github.com/{REPO}/actions/runs/{run_id})"
    if requested or count in (1, ATTEMPTS):
        try:
            say(n, message(sha, "error", text))
        except (RuntimeError, OSError, subprocess.TimeoutExpired):
            # 评论服务异常时仍要保留提交状态，避免重试计数归零。
            print(f"::warning::PR #{n} 暂时无法发送中断通知")
    return "error", desc


def sync_closed(pr, open_heads=None):
    """只更新已关闭 PR 的原提交。批准但尚未合并的 PR 仍需维护者处理。"""
    if pr["state"] != "closed" or pr["base"]["ref"] != "main":
        return
    sha = pr["head"]["sha"]
    # GitHub 状态属于提交。关闭旧 PR 不能覆盖同一提交在新 PR 中的最新状态。
    prior = for_pr(history(sha)[:1], pr)
    if not prior or prior[0]["state"] not in ("pending", "error"):
        return
    # 即便最后一条状态来自这个 PR，同一 SHA 仍可能有另一条投稿在等待审核。
    if open_heads is None:
        open_heads = {p["head"]["sha"] for p in pages(f"repos/{REPO}/pulls?state=open&base=main")}
    if sha in open_heads:
        return
    if pr.get("merged_at"):
        record(sha, "success", "Merged after review / 已审核合并", number=pr["number"])
    else:
        record(sha, "failure", CLOSED, number=pr["number"])


def reconcile(open_heads):
    if os.environ.get("GITHUB_EVENT_NAME") in ("schedule", "workflow_dispatch"):
        # 补偿漏掉的关闭事件，限制每轮的 API 开销。
        for pr in api(f"repos/{REPO}/pulls?state=closed&base=main&sort=updated&direction=desc&per_page=30"):
            sync_closed(pr, open_heads)


def scan(pr):
    n, sha = pr["number"], pr["head"]["sha"]
    if pr["draft"] or not re.fullmatch(r"[0-9a-f]{40}", sha):
        return False
    prior = prior_checks(pr)
    # 排队期间已完成的检查，不应被更早发出的 /retry 再次触发。
    requested = str(n) == RETRY_PR
    if COMMENT_AT and prior and COMMENT_AT <= prior[0].get("created_at", ""):
        requested = False
    until = queued(prior[0].get("description")) if prior else None
    count = retry_count(prior, requested) if until is None else 0 if ready(pr, until) else None
    # 规则更新后，维护者可以通过手动工作流重跑旧的审核提示。
    # 评论、定时扫描和权限不足的状态都不能触发。look 仍执行主线全部检查。
    if (requested and not COMMENT_AT and os.environ.get("GITHUB_EVENT_NAME") == "workflow_dispatch"
            and prior and (prior[0]["state"], prior[0].get("description")) == HUMAN):
        count = 0
    if count is None:
        # 权限不足已经转给维护者。只回应新的重查留言，不重复检查或变更状态。
        if (requested and COMMENT_AT and prior[0]["state"] == "pending"
                and prior[0].get("description") in (MERGE_DENIED, WORKFLOW_DIFF)):
            use(reply_language(pr["title"]))
            text = tr("已收到重查请求。此版本已通过检查，机器人没有合并权限（HTTP 403），本次未重新运行。请等待维护者合并。",
                      "Retry received. This version passed checks, but the bot cannot merge (HTTP 403). "
                      "No check was rerun. A maintainer can merge it.")
            if prior[0]["description"] == WORKFLOW_DIFF:
                guide = f"https://github.com/{REPO}/blob/main/"
                text += tr(f"也可[同步原投稿分支]({guide}zh/CONTRIBUTING.md#自动合并遇到-403)，新提交会自动触发检查。",
                           f"You may also [sync the original branch]({guide}CONTRIBUTING.md#merge-denied-with-403). "
                           "A new commit triggers a check.")
            say(n, f"**`{sha[:10]}`** {text}")
        return False
    try:
        got = look(dict(pr, queued=until is not None))
    except (subprocess.TimeoutExpired, OSError):
        got = None
    if got == DENIED:
        got = interrupted(pr, count + 1, denied=True)
    elif not got:
        print(f"::warning::PR #{n} 检查中断（第 {count + 1} 次）")
        got = interrupted(pr, count + 1, requested=requested)
    if got[0] == "success":
        # 后续 PR 或写状态失败也不应丢失页面更新。
        output("merged")
    if got != STALE:
        record(sha, *got, number=n)
    return True


def main():
    # 工作流名称只用于定位 PR，合并事实、分支和 SHA 必须从主仓库重新读取。
    closed = re.fullmatch(r"PR #(\d+) closed", os.environ.get("ARRIVAL", ""))
    if closed:
        sync_closed(pull(closed[1]))
        return
    RESULTS.clear()
    RESULTS.update(latest())
    prs = pages(f"repos/{REPO}/pulls?state=open&base=main&sort=created&direction=asc")
    # 各账号轮流处理，一个账号的大量投稿不会挤占其他人的检查
    turns, order, banned = Counter(), [], blocked()
    for i, pr in enumerate(prs):
        requested = str(pr["number"]) == RETRY_PR
        # 只用这一轮已取得的状态做预筛，不为排队额外请求 GitHub。
        # 封禁账号仍须走关闭流程。取不到状态时由 scan 做完整判断。
        s = RESULTS.get((pr["number"], pr["head"]["sha"]))
        if not requested and f"id:{pr['user'].get('id')}" not in banned:
            if pr.get("draft") or (s and queued(s.get("description")) is None and retry_count([s], False) is None):
                continue
        turns[pr["user"]["login"]] += 1
        order.append((not requested, turns[pr["user"]["login"]], i))
    records.cache_clear()
    done, broken, told = 0, [], set()
    for asked, k, i in sorted(order):
        if done >= MAX:
            break
        pr = prs[i]
        n = pr["number"]
        if asked and k > EACH:
            continue
        try:
            if f"id:{pr['user'].get('id')}" in blocked():
                turn_away(pr, told)
                done += 1
                continue
            done += scan(pr)
        except (RuntimeError, OSError, ValueError, subprocess.TimeoutExpired) as e:
            print(f"::error::PR #{n} 未能完成检查或写入结果：{type(e).__name__}")
            broken.append(n)
    reconcile({p["head"]["sha"] for p in prs})
    if broken:
        sys.exit(f"以下 PR 未能完成检查：{broken}")


if __name__ == "__main__":
    main()
