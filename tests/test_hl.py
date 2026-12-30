"""Synthetic cases only. No attachment is imported or evaluated."""
import io
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
import check, hl, lib  # noqa: E402
from hl import cli  # noqa: E402
from hl.schema import digest, forecast, labels, loads  # noqa: E402


def forecasts(rows):
    return ("case,group,pool,input_sha256,A,B\n" + "".join(
        f"{name},{group},{pool},{digest(name.encode())},{a},{b}\n" for name, group, pool, a, b in rows)).encode()


INPUT = forecasts([("b", "1", "x", 0, 1), ("a", "1", "x", 0, 0), ("c", "1", "x", 1, 2)])
TRUTH = b"case,reference,class\na,0,0\nb,2,0\nc,1,1\n"


def spec(task="paired", raw=INPUT):
    doc = cli.template("question", task)
    doc.update(n=len(raw.splitlines()) - 1, forecast_sha256=digest(raw),
               target="energy", domain="synthetic", unit="u", search="2", execution="linear",
               exposure="public", reference="test", dictionary_sha256="a" * 64)
    doc["models"][0]["hex"] = "0011"
    doc["models"][1]["hex"] = "02"
    return doc


def score(doc, raw, truth):
    data = forecast(doc, raw)
    values = labels(doc["task"], data, truth)
    return hl.compare(doc, data, values, doc["analyses"][0])


class Scores(unittest.TestCase):
    def test_exact_scalar_and_overlapping_intervals(self):
        raw = forecasts([("x", "1", "all", 1, "1.0000000000000000001"), ("y", "2", "all", "1/3", "1/2")])
        doc = spec("scalar", raw)
        r = score(doc, raw, b"case,low,high\nx,0,0\ny,0,0\n")
        self.assertTrue(r["criterion_met"])
        self.assertEqual(r["results"]["A"]["high"], 1)
        r = score(doc, raw, b"case,low,high\nx,0,1\ny,0,0\n")
        self.assertFalse(r["criterion_met"])
        self.assertEqual(r["frontier"], ["A", "B"])
        with self.assertRaisesRegex(ValueError, "reversed"):
            score(doc, raw, b"case,low,high\nx,2,1\ny,0,0\n")

    def test_group_weighting_ties_rounding_and_cap(self):
        raw = forecasts([(c, group, pool, 0, rank) for group, pool, pair in
                         [("1", "x", "ab"), ("1", "y", "cd"), ("2", "x", "ef")]
                         for c, rank in zip(pair, [1, 0])])
        truth = b"case,reference\nf,0\ne,4\nd,6\nc,0\nb,6\na,0\n"
        doc = spec("shortlist", raw)
        r = score(doc, raw, truth)
        self.assertTrue(r["criterion_met"])
        self.assertEqual(r["results"]["A"]["mean"], 2)
        self.assertEqual(r["results"]["B"]["mean"], 3)
        self.assertEqual(r["results"]["A"]["pools"][0]["selected"], ["a"])
        self.assertEqual(r["results"]["A"]["pools"][0]["near_recall"], 1)
        doc["analyses"][0]["max_pool"] = "3"
        self.assertFalse(score(doc, raw, truth)["criterion_met"])
        doc["analyses"][0]["budget"] = "0.51"
        r = score(doc, raw, truth)
        self.assertFalse(r["criterion_met"])
        self.assertEqual(r["frontier"], ["B"])

    def test_paired_missing_and_absent_are_not_zero_loss(self):
        doc = spec()
        for truth, reason in [(TRUTH, "missed"), (TRUTH.replace(b"c,1,1", b"c,1,0"), "absent")]:
            r = score(doc, INPUT, truth)
            self.assertFalse(r["criterion_met"])
            self.assertEqual(r["frontier"], [])
            a = r["results"]["A"]
            self.assertIsNone(a["worst"])
            self.assertEqual(a["pools"][0]["classes"]["1"]["state"], reason)
        doc["analyses"][0]["budget"] = "1"
        self.assertTrue(score(doc, INPUT, TRUTH)["criterion_met"])

    def test_manifest_limits(self):
        for update in (dict(version=True), dict(command="run"), dict(n=False), dict(baseline="A"),
                       dict(models=[dict(id="A", hex="11"), dict(id="B", hex="11")]),
                       dict(analyses=[dict(role="secondary", budget="1/3", max_pool="0"),
                                      dict(role="primary", budget="1", max_pool="1")]),
                       dict(analyses=[dict(role="primary", budget="1/5", max_pool="0"),
                                      dict(role="secondary", budget="0.2", max_pool="1")])):
            with self.subTest(update=update), self.assertRaises(ValueError):
                forecast(loads(cli.encode({**spec(), **update})), INPUT)
        for raw in (b'{"version":1,"version":1}', b'{"version":NaN}', b"[" * 2000, b" " * 65537):
            with self.assertRaises(ValueError):
                loads(raw)

    def test_rehashed_invalid_rows(self):
        for raw in (INPUT.replace(b",0,0", b",NaN,0"), INPUT.replace(b"\nb,", b"\na,"),
                    INPUT.replace(digest(b"a").encode(), digest(b"c").encode()),
                    INPUT.replace(b",0,0", b",1/0,0")):
            with self.assertRaises(ValueError):
                forecast(spec(raw=raw), raw)
        for bad in (TRUTH[:-6], TRUTH + b"a,0,0\n", TRUTH.replace(b"c,1,1", b"c,1,2"),
                    TRUTH.replace(b",0,0", b",inf,0"), TRUTH.replace(b",0,0", b",1/3,0")):
            with self.assertRaises(ValueError):
                score(spec(), INPUT, bad)


class Attachments(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.git("init", "-q")
        self.git("config", "core.autocrlf", "false")
        self.put(".gitattributes", "* -text\n")
        self.entry("question", "", False)
        self.before = self.commit()
        self.entry("frozen", "question", True)
        self.command("init", "frozen")
        self.put(".cache/hl/frozen.json", cli.encode(spec()))
        self.put("problems/demo/files/frozen/forecast.csv", INPUT)
        self.command("freeze", "frozen")
        self.pinned = self.commit()
        self.entry("scored", "frozen", True)
        self.put("problems/demo/files/scored/labels.csv", TRUTH)
        self.command("evaluate", "scored")
        self.path = "problems/demo/files/scored/hl.json"
        self.doc = loads((self.root / self.path).read_bytes())

    def git(self, *args):
        return subprocess.check_output(["git", "-c", "user.name=Test", "-c", "user.email=test@example.org",
                                        "-c", "commit.gpgsign=false", *args], cwd=self.root).decode().strip()

    def commit(self):
        self.git("add", "problems")
        self.git("commit", "-qm", "synthetic")
        return self.git("rev-parse", "HEAD")

    def put(self, name, value):
        dest = self.root / name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(value if isinstance(value, bytes) else value.encode())

    def entry(self, name, up, result, uses=None):
        if uses is None:
            uses = up if name == "scored" else ""
        self.put(f"problems/demo/entries/{name}.md",
                 f"---\nby: ann\nfrom: {up}\nuses: [{uses}]\n---\n# Synthetic\n\n" +
                 ("## Evidence\nObserved.\n" if result else "## Open problems\nConsider this.\n"))

    def command(self, action, name):
        out = io.StringIO()
        world = lib.World(lib.read_files(self.root))
        entry = world.entries[name]
        with redirect_stdout(out):
            cli.run(SimpleNamespace(action=action, task="paired", json=True),
                    self.root, world, entry, "HEAD", entry.author)
        return out.getvalue()

    def errors(self, base=None, tip=None, **update):
        files = lib.read_files(self.root)
        new = {p: files.pop(p) for p in list(files) if p.endswith("/scored.md")}
        uploads = {self.path: cli.encode({**self.doc, **update}), self.path.replace("hl.json", "labels.csv"): TRUTH}
        with patch.object(check, "ROOT", self.root), patch.object(check, "read_files", return_value=files):
            return check.attachments({p: len(v) for p, v in uploads.items()}, uploads.get, new,
                                     hl_base=base or self.pinned, base=tip)[0]

    def test_two_submissions_and_static_journal(self):
        self.assertEqual(self.errors(), [])
        before = self.git("status", "--porcelain")
        report = json.loads(self.command("replay", "scored"))
        self.assertEqual(self.git("status", "--porcelain"), before)
        self.assertEqual(report["scope"], "static-replay")
        self.assertFalse(report["analyses"][0]["criterion_met"])
        world = lib.World(lib.read_files(self.root))
        summary = hl.summary(self.root, world, world.entries["scored"])
        self.assertEqual(summary["analyses"][0]["missing"], 1)
        self.assertNotIn("results", summary["analyses"][0])
        self.assertEqual(hl.summary(self.root, world, world.entries["frozen"])["kind"], "freeze")
        self.put("problems/demo/files/frozen/forecast.csv.hidden", "hidden")
        with self.assertRaisesRegex(ValueError, "hidden"):
            hl.summary(self.root, world, world.entries["scored"])

    def test_ancestry_and_digests(self):
        self.assertTrue(self.errors(base=self.before))
        self.assertTrue(self.errors(freeze_commit=self.before))
        self.assertTrue(self.errors(freeze_commit="HEAD"))
        self.assertTrue(self.errors(freeze_sha256="0" * 64))
        self.assertTrue(self.errors(labels_sha256="0" * 64))
        self.assertTrue(self.errors(freeze="another"))
        self.put("problems/demo/files/frozen/forecast.csv", b"edited locally")
        self.assertEqual(self.errors(), [])  # Working copy cannot override the submitted predictions.
        changed = self.commit()
        self.assertTrue(self.errors(base=changed))
        self.assertTrue(self.errors(base=changed, freeze_commit=changed))
        self.assertTrue(self.errors(tip=changed))

    def test_wrong_relation_or_owner(self):
        self.entry("scored", "frozen", True, uses="")
        self.assertIn("uses", "".join(self.errors()))
        self.entry("scored", "question", True)
        self.assertTrue(self.errors())
        with self.assertRaises(ValueError):
            self.command("init", "frozen")  # Already published.
        self.entry("scored", "frozen", False)
        self.assertTrue(self.errors())
        with self.assertRaises(ValueError):
            self.command("evaluate", "scored")

    def test_freeze_submission_and_conflicting_files(self):
        records = lib.read_files(self.root)
        path = "problems/demo/entries/frozen.md"
        new = {path: records.pop(path)}
        folder = "problems/demo/files/frozen/"
        uploads = {folder + name: (self.root / folder / name).read_bytes()
                   for name in ["hl.json", "forecast.csv"]}

        def errors():
            with patch.object(check, "read_files", return_value=records):
                return check.attachments({p: len(v) for p, v in uploads.items()}, uploads.get, new)[0]

        self.assertEqual(errors(), [])
        uploads[folder + "labels.csv"] = TRUTH
        self.assertTrue(errors())
        del uploads[folder + "labels.csv"]
        uploads[folder + "forecast.csv"] = b"x"
        self.assertIn("digest", "".join(errors()))
        del uploads[folder + "forecast.csv"]
        self.assertTrue(errors())

    def test_upstream_hides_data_after_branch_forked(self):
        self.put("problems/demo/files/frozen/forecast.csv.hidden", "withdrawn")
        self.assertIn("hidden", "".join(self.errors(tip=self.commit())))
