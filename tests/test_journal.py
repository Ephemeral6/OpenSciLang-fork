"""Journal interaction and packaging tests. Never publish anything."""
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


class Journal(unittest.TestCase):
    @unittest.skipUnless(shutil.which("node"), "Node.js required for the search interaction test")
    def test_search(self):
        subprocess.run(["node", "tests/journal_search.js"], cwd=ROOT, check=True)

    @unittest.skipUnless(shutil.which("node"), "Node.js required for the formula test")
    def test_formulas(self):
        subprocess.run(["node", "tests/journal_formulas.js"], cwd=ROOT, check=True)

    @unittest.skipUnless(shutil.which("node"), "Node.js required for the canvas interaction test")
    def test_model_drag(self):
        subprocess.run(["node", "tests/journal_drag.js"], cwd=ROOT, check=True)

    def test_build_both_editions(self):
        with tempfile.TemporaryDirectory() as folder:
            out = Path(folder)
            result = subprocess.run([sys.executable, "docs/site/tools/journal.py", "--output", folder],
                                    cwd=ROOT, capture_output=True, encoding="utf-8")
            self.assertEqual(result.returncode, 0, result.stderr)
            site = out / "site"
            index = json.loads((site / "research.json").read_text(encoding="utf-8"))
            html = (out / "OpenSciLang-Journal.html").read_text(encoding="utf-8")
            data = re.search(r'<script type="application/json" id="edition">(.*?)</script>', html)[1]
            self.assertNotIn("<", data)
            self.assertNotIn('src="journal.js"', html)
            offline = json.loads(data)
            self.assertEqual(index["sha"], offline["sha"])
            self.assertEqual(len(index["records"]), len(offline["records"]))
            self.assertTrue(index["records"])
            for brief, full in zip(index["records"], offline["records"]):
                self.assertNotIn("body", brief)
                self.assertNotEqual(brief["status"], "已隐藏")
                self.assertNotEqual(brief["problem"], "engineering")
                doc = site / "records" / ("r-" + brief["id"] + ".json")
                self.assertEqual({**brief, **json.loads(doc.read_text(encoding="utf-8"))}, full)
            # The artifact contains rendered data only. Untrusted attachments stay in GitHub.
            self.assertFalse(any(p.is_symlink() for p in site.rglob("*")))
            self.assertEqual({p.name for p in site.iterdir()},
                             {"index.html", "journal.js", "journal.css", "art", "records", "research.json"})
            self.assertTrue(offline["art"]["ice"].startswith("data:image/webp;base64,"))
            self.assertEqual(set(index["energy"]), set(index["xyz"]))
            self.assertEqual(len(index["xyz"]["90"]), 270)
            self.assertEqual(index["energy"]["150"][-1], -3.6)
            for gap, expected in [(3, 24), (4, 26)]:
                hits = [r for r in index["examples"] if len(r[2]) <= gap and r[3]]
                self.assertEqual(len(hits), expected)
