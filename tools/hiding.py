"""隐藏、恢复和撤回记录。原内容保留在 Git 历史中，因此隐藏后可以恢复。"""
import json, shutil, subprocess
from lib import LANGS, ROOT, hide, language, parse, tr


def git(*a, check=True):
    r = subprocess.run(["git", "-c", "core.quotepath=off", *a], cwd=ROOT, capture_output=True, check=check)
    return r.stdout.decode("utf-8", errors="replace") if not r.returncode else ""


def folders(x):
    """记录的附件目录和单独的译文文件。"""
    top = f"problems/{x.problem}"
    return [f"{top}/files/{x.id}", *(f"{top}/translations/{x.id}.{lang}.md" for lang in LANGS)]


def shared(x):
    """课题中各条记录共用的译文文件。"""
    return [f"problems/{x.problem}/translations/{key}.{lang}.json" for key in ("titles", "fields") for lang in LANGS]


def save(path, data):
    (ROOT / path).write_text(json.dumps(data, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")


def conceal(x, reason, at):
    """隐藏一条记录，删除它的附件和译文。"""
    f = ROOT / x.path
    f.write_bytes(hide(f.read_text(encoding="utf-8"), reason, at).encode("utf-8"))
    files, *texts = folders(x)
    shutil.rmtree(ROOT / files, ignore_errors=True)
    for path in texts:
        (ROOT / path).unlink(missing_ok=True)
    for path in shared(x):
        if (ROOT / path).exists():
            data = json.loads((ROOT / path).read_text(encoding="utf-8"))
            if data.pop(x.id, None) is not None:
                save(path, data)


def restore(x):
    """将一条记录及其附件和译文恢复到隐藏之前的内容。返回是否找到。"""
    for commit in git("log", "--first-parent", "-m", "--format=%H", "--", x.path).split():
        old = git("show", f"{commit}^:{x.path}", check=False)
        if old and not parse(old)[0].get("hidden"):
            break
    else:
        return False
    for path in [x.path, *folders(x)]:
        if git("ls-tree", "--name-only", f"{commit}^", "--", path):
            git("checkout", f"{commit}^", "--", path)
    for path in shared(x):
        text = git("show", f"{commit}^:{path}", check=False)
        if text and x.id in (data := json.loads(text)):
            now = json.loads((ROOT / path).read_text(encoding="utf-8")) if (ROOT / path).exists() else {}
            save(path, {**now, x.id: data[x.id]})
    return True


def withdrawal(x, reason, by, uid, at, **more):
    """作者撤回记录 x 的说明，也是一条记录。"""
    head = {"by": by, "by_id": uid, "ai": tr("未使用", "none"), "decided": "human", "at": at, "from": x.id, "uses": "[]", "lang": language(reason), "about": x.id, "result": "withdrawn", **more}
    return "\n".join(["---", *(f"{k}: {v}" for k, v in head.items() if v), "---", "", tr(f"# 撤回：{x.id}", f"# Withdrawal: {x.id}"), "", tr("## 撤回原因", "## Reason for withdrawal"), reason.strip(), ""])
