"""Draft helpers and static HL replay. No Git writes or network calls."""
import json

from lib import tr
from . import evaluate, folder, frozen, git, local, parent, source_at
from .schema import MAX_CSV, MAX_JSON, digest, loads, require


def configure(parser):
    sub = parser.add_subparsers(dest="action", required=True)
    for action in ("init", "freeze", "evaluate", "replay"):
        cmd = sub.add_parser(action)
        cmd.add_argument("id")
        if action == "init":
            cmd.add_argument("--task", required=True, choices=("scalar", "shortlist", "paired"))
        if action == "replay":
            cmd.add_argument("--json", action="store_true")


def template(question, task):
    primary = dict(role="primary")
    if task != "scalar":
        primary.update(budget="1/5", max_pool="5")
        if task == "shortlist":
            primary.update(near="5")
    return dict(version=1, kind="freeze", question=question, task=task, target="", unit="", domain="",
                reference="", dictionary_sha256="", search="", execution="", exposure="",
                models=[dict(id="A", hex=""), dict(id="B", hex="")],
                candidate="A", baseline="B", analyses=[primary])


def encode(doc):
    return (json.dumps(doc, ensure_ascii=False, allow_nan=False, indent=2) + "\n").encode("utf-8")


def create(root, relative, raw):
    path = root / relative
    require(path.resolve() == root.resolve() / relative, "invalid output path")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as f:
        f.write(raw)
    print(tr("已创建", "Created"), relative)


def run(args, root, world, entry, upstream, account):
    path = folder(entry)
    draft = f".cache/hl/{entry.id}.json"
    manifest = path + "/hl.json"
    up = parent(world, entry)
    if args.action != "replay":
        require(account and entry.author == account and not git(root, "ls-tree", upstream, "--", entry.path),
                "only your own unpublished record can be edited")
    if args.action == "init":
        require(not up.claim, "start a freeze from a question")
        create(root, draft, encode(template(up.id, args.task)))
        print(tr("填写草稿并准备预测表", "Fill in the draft and prepare"), path + "/forecast.csv")
        print("python3 tools/hub.py hl freeze", entry.id)
        return
    if args.action == "freeze":
        doc = loads(local(root, draft, MAX_JSON))
        predictions = local(root, path + "/forecast.csv", MAX_CSV)
        doc.update(n=len(predictions.splitlines()) - 1, forecast_sha256=digest(predictions))
        raw = encode(doc)
        frozen(world, entry, raw, predictions)
        create(root, manifest, raw)
        print("python3 tools/hub.py check")
        return

    base = git(root, "merge-base", upstream, "HEAD").decode().strip()
    outcomes = local(root, path + "/labels.csv", MAX_CSV)
    if args.action == "evaluate":
        spec = local(root, folder(up) + "/hl.json", MAX_JSON)
        raw = encode(dict(version=1, kind="evaluation", freeze=up.id, freeze_commit=base,
                          freeze_sha256=digest(spec), labels_sha256=digest(outcomes)))
    else:
        raw = local(root, manifest, MAX_JSON)
    report = evaluate(world, entry, raw, outcomes,
                      lambda ancestor, commit: source_at(root, base, ancestor, commit, upstream))
    if args.action == "evaluate":
        create(root, manifest, raw)
        print("python3 tools/hub.py hl replay", entry.id)
    elif args.json:
        print(json.dumps(report, ensure_ascii=False, allow_nan=False))
    else:
        print(tr("仅重放数据，不计为独立复核", "Static replay only. No independent verification."))
        print(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False))
