"""Collect reader answers for the ai-critic pilot.

Run: python -I run_readers.py DATADIR RUNDIR [condition ...]
DATADIR holds items.json (from testset.py); answers go to DATADIR/raw/.
RUNDIR must be an empty directory outside any repository: readers start there
so that no project files, git state or instructions are in their context.
Every attempt is saved, failures included; an existing successful answer is
not requested again.
"""
import concurrent.futures as cf
import json
import os
import shutil
import subprocess
import sys
import time

SYSTEM = "You are a careful scientific reader."

DEFINITION = (
    "Count as an error only a step whose content is wrong (wrong formula, wrong value or "
    "unit conversion, wrong arithmetic, wrong sign, or an invalid inference) such that a "
    "number or conclusion changes beyond the stated rounding. Do not count notation, style, "
    "rounding within the stated precision, or omitted caveats.")

PLAIN = (
    "Below is a short scientific claim with a numbered derivation. Check whether the "
    "derivation and its final claim are correct.\n\n" + DEFINITION + "\n\n"
    "Work from your own knowledge and reasoning only; do not use tools or run commands.\n\n"
    "End your reply with exactly these three lines:\n"
    "VERDICT: ERROR or NO_ERROR\n"
    "STEP: <number of the first erroneous step, or NONE>\n"
    "REASON: <one sentence>\n\n")

CRITIC = (
    "You are assigned as a dedicated critic. Your only job is to find errors in the short "
    "scientific claim and numbered derivation below.\n\n" + DEFINITION + "\n\n"
    "Every criticism must carry checkable evidence: an explicit independent recomputation "
    "of the step with the numbers shown, a dimensional or unit check, a limiting case or "
    "counterexample, or a precisely stated standard formula or constant. A criticism "
    "without such evidence will be discarded. Do not report an error you cannot support "
    "with such evidence; if after a serious attempt you find none, answer NO_ERROR.\n\n"
    "Work from your own knowledge and reasoning only; do not use tools or run commands.\n\n"
    "End your reply with exactly these four lines:\n"
    "VERDICT: ERROR or NO_ERROR\n"
    "STEP: <number of the first erroneous step, or NONE>\n"
    "EVIDENCE: <the checkable evidence in one or two lines, or NONE>\n"
    "REASON: <one sentence>\n\n")

CLAUDE_MODELS = {"haiku": "claude-haiku-5-5", "sonnet": "claude-sonnet-5-5"}
GPT_MODEL = "gpt-6.3-astra"

# condition -> (prompt name, model key, replicates)
CONDITIONS = {
    "plain_haiku": ("plain", "haiku", 1),
    "plain_sonnet": ("plain", "sonnet", 1),
    "plain_gpt": ("plain", "gpt", 1),
    "critic_haiku": ("critic", "haiku", 3),
    "recheck_haiku": ("plain", "haiku", 3),
    "critic_sonnet": ("critic", "sonnet", 3),
    "recheck_sonnet": ("plain", "sonnet", 3),
    "critic_gpt": ("critic", "gpt", 1),
    "recheck_gpt": ("plain", "gpt", 1),
}
BUDGET_USD = 11.0


def claude_cmd(model):
    return ["claude", "-p", "--model", CLAUDE_MODELS[model], "--effort", "medium",
            "--setting-sources", "project,local", "--strict-mcp-config", "--tools", "",
            "--disable-slash-commands", "--system-prompt", SYSTEM,
            "--no-session-persistence", "--output-format", "json", "--max-budget-usd", "0.5"]


def gpt_cmd():
    return ["codex", "exec", "--ephemeral", "--skip-git-repo-check", "-s", "read-only",
            "-m", GPT_MODEL, "--json", "-"]


def ask(model, prompt, rundir):
    env = dict(os.environ, CLAUDE_CODE_DISABLE_AUTO_MEMORY="1")
    cmd = gpt_cmd() if model == "gpt" else claude_cmd(model)
    exe = shutil.which(cmd[0]) or cmd[0]
    t0 = time.time()
    try:
        p = subprocess.run([exe] + cmd[1:], input=prompt, capture_output=True, text=True,
                           encoding="utf-8", cwd=rundir, env=env, timeout=600)
        out, rc = p.stdout, p.returncode
    except subprocess.TimeoutExpired:
        out, rc = "", "timeout"
    rec = {"returncode": rc, "seconds": round(time.time() - t0, 1)}
    if model == "gpt":
        events = [json.loads(l) for l in out.splitlines() if l.startswith("{")]
        msgs = [e["item"]["text"] for e in events if e.get("type") == "item.completed"
                and e["item"].get("type") == "agent_message"]
        rec["tool_items"] = [e["item"].get("type") for e in events if e.get("type") == "item.completed"
                             and e["item"].get("type") not in ("agent_message", "reasoning")]
        usage = [e.get("usage") for e in events if e.get("type") == "turn.completed"]
        rec.update(answer=msgs[-1] if msgs else None, usage=usage[-1] if usage else None,
                   cost_usd=None, ok=bool(msgs) and rc == 0)
    else:
        try:
            j = json.loads(out)
        except ValueError:
            j = {}
        rec.update(answer=j.get("result"), usage=j.get("usage"),
                   cost_usd=j.get("total_cost_usd"),
                   ok=rc == 0 and not j.get("is_error", True) and bool(j.get("result")))
    if not rec["ok"]:
        rec["raw_tail"] = out[-500:]
    return rec


def main(datadir, rundir, conds):
    items = json.load(open(os.path.join(datadir, "items.json"), encoding="utf-8"))
    raw = os.path.join(datadir, "raw")
    spent = 0.0
    for name in os.listdir(raw) if os.path.isdir(raw) else []:
        for fn in os.listdir(os.path.join(raw, name)):
            spent += json.load(open(os.path.join(raw, name, fn), encoding="utf-8")).get("cost_usd") or 0
    print("spent so far: %.3f USD" % spent)
    jobs = []
    for c in conds:
        pname, model, reps = CONDITIONS[c]
        os.makedirs(os.path.join(raw, c), exist_ok=True)
        for it in items:
            for r in range(1, reps + 1):
                stem = "%s_r%d" % (it["id"], r)
                done = [fn for fn in os.listdir(os.path.join(raw, c)) if fn.startswith(stem + "_a")]
                if any(json.load(open(os.path.join(raw, c, fn), encoding="utf-8"))["ok"] for fn in done):
                    continue
                jobs.append((c, pname, model, it, stem, len(done) + 1))

    def run(job):
        c, pname, model, it, stem, attempt = job
        prompt = (PLAIN if pname == "plain" else CRITIC) + it["text"] + "\n"
        rec = ask(model, prompt, rundir)
        rec.update(condition=c, item=it["id"], prompt_name=pname,
                   model=GPT_MODEL if model == "gpt" else CLAUDE_MODELS[model], attempt=attempt)
        path = os.path.join(raw, c, "%s_a%d.json" % (stem, attempt))
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(rec, f, indent=1, ensure_ascii=False)
        return rec

    workers = 3 if any(j[2] == "gpt" for j in jobs) else 4
    with cf.ThreadPoolExecutor(workers) as ex:
        futs = [ex.submit(run, j) for j in jobs]
        for fu in cf.as_completed(futs):
            rec = fu.result()
            spent += rec.get("cost_usd") or 0
            print(rec["condition"], rec["item"], "ok" if rec["ok"] else "FAILED",
                  rec["seconds"], "s, total %.3f USD" % spent, flush=True)
            if spent > BUDGET_USD:
                print("budget reached, stopping")
                for f2 in futs:
                    f2.cancel()
                break


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3:] or list(CONDITIONS))
