"""Optional frozen forecasts and read-only evaluation of data attachments."""
import subprocess
from pathlib import Path

from .metrics import compare
from .schema import MAX_CSV, MAX_JSON, digest, forecast, keys, labels, loads, matches, require


def folder(entry):
    return f"problems/{entry.problem}/files/{entry.id}"


def local(root, relative, limit):
    path = root / relative
    require(path.resolve() == root.resolve() / relative and not path.is_symlink()
            and path.is_file() and not Path(str(path) + ".hidden").exists(), "missing or hidden " + relative)
    with path.open("rb") as f:
        raw = f.read(limit + 1)
    require(len(raw) <= limit, "oversized " + relative)
    return raw


def git(root, *args):
    result = subprocess.run(["git", *args], cwd=root, capture_output=True)
    require(result.returncode == 0, "missing freeze or invalid Git ancestry (fetch full upstream history)")
    return result.stdout


def committed(root, ref, path, limit):
    listing = git(root, "ls-tree", "-l", "-z", ref, "--", path, path + ".hidden").split(b"\0")
    require(len(listing) == 2, "missing or hidden ancestor file " + path)
    info, name = listing[0].split(b"\t", 1)
    mode, kind, oid, size = info.split()
    require(name == path.encode("ascii") and mode in (b"100644", b"100755")
            and kind == b"blob" and int(size) <= limit, "invalid ancestor file " + path)
    return git(root, "cat-file", "blob", oid.decode("ascii"))


def ancestor(root, base, entry, commit, tip=None):
    """Only accept a freeze already present in the common history, never in the PR overlay."""
    require(matches(r"[0-9a-f]{40}", commit), "expected a full freeze commit SHA")
    git(root, "merge-base", "--is-ancestor", commit, base)
    path = folder(entry)
    paths = [entry.path, path + "/hl.json", path + "/forecast.csv"]
    pieces = []
    for name, limit in zip(paths, [100_000, MAX_JSON, MAX_CSV]):
        raw = committed(root, base, name, limit)
        if commit != base:
            require(raw == committed(root, commit, name, limit), "freeze changed since pinned commit")
        if tip and tip != base:
            require(raw == committed(root, tip, name, limit), "freeze no longer matches upstream")
        pieces.append(raw)
    return pieces


def parent(world, entry):
    up = world.entries.get(entry.get("from"))
    require(not entry.gone and not entry.notice and not entry.get("about") and up and not up.gone
            and not up.notice and up.problem == entry.problem and up.id != entry.id,
            "requires a visible same-topic from parent, not a verification")
    return up


def frozen(world, entry, raw, predictions):
    up = parent(world, entry)
    doc = loads(raw)
    require(doc.get("question") == up.id and not up.claim, "freeze must follow its question")
    return doc, forecast(doc, predictions)


def evaluate(world, entry, raw, outcomes, source):
    """The checker and CLI use Git. The shallow journal can only check visible file digests."""
    up = parent(world, entry)
    doc = loads(raw)
    keys(doc, "version kind freeze freeze_commit freeze_sha256 labels_sha256")
    require(doc["kind"] == "evaluation" and doc["freeze"] == up.id and entry.claim,
            "evaluation must report a result from the named freeze")
    require(not up.claim or up.id in entry.list("uses"), "include the freeze result in uses")
    require(matches(r"[0-9a-f]{40}", doc["freeze_commit"]), "invalid commit SHA")
    require(digest(outcomes) == doc["labels_sha256"], "labels digest mismatch")
    spec, predictions = source(up, doc["freeze_commit"])
    require(digest(spec) == doc["freeze_sha256"], "freeze digest mismatch")
    protocol, data = frozen(world, up, spec, predictions)
    truth = labels(protocol["task"], data, outcomes)
    fields = ("task", "target", "unit", "question", "candidate", "baseline", "n")
    return dict(**{k: protocol[k] for k in fields}, freeze=up.id, freeze_sha256=digest(spec),
                scope="static-replay", analyses=[compare(protocol, data, truth, a) for a in protocol["analyses"]])


def source_at(root, base, up, commit, tip=None):
    from lib import Entry
    text, spec, predictions = ancestor(root, base, up, commit, tip)
    original = Entry(up.path, text.decode("utf-8"))
    require(original.get("from") == up.get("from") and original.claim == up.claim
            and not original.hidden and not original.get("about"),
            "ancestor record mismatch")
    return spec, predictions


def check(world, entry, sizes, read, root, base, tip=None):
    path = folder(entry)

    def take(name, limit):
        key = path + "/" + name
        require(key in sizes and sizes[key] <= limit and key + ".hidden" not in sizes, "missing or oversized " + name)
        return read(key)

    raw = take("hl.json", MAX_JSON)
    if loads(raw)["kind"] == "freeze":
        require(path + "/labels.csv" not in sizes, "labels belong on a separate evaluation")
        frozen(world, entry, raw, take("forecast.csv", MAX_CSV))
    else:
        require(path + "/forecast.csv" not in sizes, "predictions belong on the freeze")
        evaluate(world, entry, raw, take("labels.csv", MAX_CSV),
                 lambda up, commit: source_at(root, base, up, commit, tip))


def summary(root, world, entry):
    """The journal may be built from a shallow tree. Only display digest-matched public data."""
    def get(x, name):
        return local(root, folder(x) + "/" + name, MAX_JSON if name == "hl.json" else MAX_CSV)

    raw = get(entry, "hl.json")
    if loads(raw)["kind"] == "freeze":
        doc, _ = frozen(world, entry, raw, get(entry, "forecast.csv"))
        return dict(kind="freeze", task=doc["task"], n=doc["n"], target=doc["target"], unit=doc["unit"])
    report = evaluate(world, entry, raw, get(entry, "labels.csv"),
                      lambda up, _: (get(up, "hl.json"), get(up, "forecast.csv")))
    for analysis in report["analyses"]:
        results = analysis.pop("results")
        candidate = results[report["candidate"]]
        analysis["bytes"] = candidate["bytes"]
        metric = "high" if "groups" in candidate else "mean" if "mean" in candidate else "worst"
        analysis["scores"] = [results[report[k]][metric] for k in ("candidate", "baseline")]
        if "pools" in candidate:
            analysis["selected"] = candidate["selected"]
            analysis["missing"] = candidate.get("missing", 0)
    return dict(kind="evaluation", **report)
