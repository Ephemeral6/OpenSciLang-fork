"""Public and local commands on two snapshots, with no GitHub or model calls."""
import io
import json
import sys
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from trusted import trust_everyone


def setUpModule():
    global hub, lib
    with patch.object(sys, "path", [str(Path(__file__).resolve().parents[1] / "tools"), *sys.path]):
        import hub, lib


class CommunityCLI(unittest.TestCase):
    def setUp(self):
        trust_everyone(self, lib)
        self.addCleanup(lib.use, lib.tr("zh", "en"))
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = patch.object(lib, "ROOT", Path(temp.name).resolve())
        root.start()
        self.addCleanup(root.stop)
        self.files = {
            "problems/sky/entries/sky.md": "---\nby: Ann\n---\n# Sky",
            "problems/sky/entries/star.md": "---\nby: Ann\nfrom: sky\n---\n# Star\n## Evidence\nSample",
        }

    def call(self, *args, fail=False):
        with patch.object(sys, "argv", ["hub.py", *args, "--json"]), redirect_stdout(io.StringIO()) as out, \
                patch.object(hub, "world", return_value=lib.World(self.files)), patch.object(hub, "login", return_value="bob"), patch.object(hub, "login_id", return_value=None), \
                patch.object(hub, "saved", return_value="en"), patch.object(hub, "api", side_effect=AssertionError):
            if fail:
                with self.assertRaises(SystemExit):
                    hub.main()
            else:
                hub.main()
            return json.loads(out.getvalue())

    def test_from_plan_to_feedback(self):
        self.assertEqual(self.call("assist", "--minutes", "10")["tasks"][0]["id"], "star")
        self.assertTrue(self.call("follow", "star")["changed"])
        self.assertEqual(self.call("following")[0]["title"], "Star")
        self.assertEqual(self.call("updates"), [])
        self.files["problems/sky/entries/review.md"] = (
            "---\nby: Bob\nfrom: sky\nabout: star\nresult: holds\n---\n# Review\n## Evidence\nSample")
        events = self.call("updates", "--lang", "zh")
        self.assertEqual({e["id"] for e in events}, {"review", "star"})
        self.assertEqual(self.call("updates", "--lang", "zh", "--mark-read"), events)
        self.assertFalse(self.call("updates"))
        self.assertTrue(self.call("unfollow", "star")["changed"])
        self.assertEqual(self.call("assist")["tasks"], [])
        self.assertEqual(self.call("profile", "ann")["incoming"], self.call("profile")["outgoing"])
        self.assertEqual(self.call("study", "--topic", "sky")["metrics"]["verify"]["ids"], ["review"])

    def test_exploration_offline(self):
        src = lib.ROOT / "input.json"
        src.write_text('[{"title":"Signal?"},{"title":"Signal"},{"title":"Noise","url":"example"}]')
        with patch.object(hub, "current_account", side_effect=AssertionError):
            data = self.call("explore", "--sources", str(src), "--seed", "12")
            self.assertEqual(len(data["materials"]), 2)
            self.assertNotIn("sky", json.dumps(data))
            self.assertEqual(self.call("explore", "--question", "star")["question"]["id"], "sky")
            src.write_text('[{"question":"Sky?"}]')
            self.assertEqual(self.call("explore", "--compare", str(src))["candidates"][0]["inspect"][0]["id"], "sky")
            self.assertIn("error", self.call("explore", "--sources", str(src), fail=True))
            self.assertIn("error", self.call("explore", "--question", "absent", fail=True))

    def test_invalid_options(self):
        for args in [("assist", "--minutes", "-1"), ("study", "--topic", "absent"), ("follow", "../bad")]:
            self.assertIn("error", self.call(*args, fail=True))
