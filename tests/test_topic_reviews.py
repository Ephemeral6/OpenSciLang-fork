"""Topic reviews use the public catalog and the canonical verdicts."""
from contextlib import redirect_stdout
import io
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from trusted import trust_everyone


def setUpModule():
    global lib, Catalog, reviews, pages, cli
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
    try:
        import lib
        from discovery.catalog import Catalog
        from discovery import reviews, pages, cli
    finally:
        sys.path.pop(0)


class TopicReview(unittest.TestCase):
    def setUp(self):
        trust_everyone(self, lib)
        self.addCleanup(lib.use, lib.tr("zh", "en"))
        lib.use("en")
        self.files = {}
        self.add("sky", title="Sky", body="## Goals\n1. **Trace** light\n2. Compare observations")

    def add(self, xid, fields="", body="## Evidence\nData", by="ann", topic="sky", title=None):
        parent = "" if xid == topic else topic
        self.files[f"problems/{topic}/entries/{xid}.md"] = (
            f"---\nby: {by}\nat: 20270101-0000{len(self.files):02}\nfrom: {parent}\n"
            f"{fields}\n---\n# {title or xid}\n{body}")

    def snapshot(self):
        w = lib.World(self.files)
        self.assertFalse(w.bad)
        return Catalog(w, notes={})

    def data(self):
        return reviews.review(self.snapshot(), "sky")

    def check(self, xid, target, result="holds", fields="coverage: full", by="bob"):
        self.add(xid, f"about: {target}\nresult: {result}\n{fields}", by=by)

    def cli(self, topic=None, as_json=True):
        args = SimpleNamespace(category="review", topic=topic, search="", json=as_json)
        with redirect_stdout(io.StringIO()) as out:
            cli.run(self.snapshot().w, args)
        return json.loads(out.getvalue()) if as_json else out.getvalue()

    def test_new_topic_and_empty_topic_need_no_registration(self):
        self.assertEqual(self.data()["goal"], "Trace light")
        self.assertEqual(self.data()["rows"], [])
        self.assertEqual(self.data()["focus"], "sky")
        self.add("future", topic="future", body="## Background\nClouds", title="New topic")
        self.add("study", topic="future")
        for lang in ("zh", "en"):
            lib.use(lang)
            c = self.snapshot()
            docs = pages.pages(c)
            items = self.cli()
            self.assertEqual([r["topic"] for r in items], c.topics)
            self.assertEqual(self.cli("future")["focus"], "study")
            for item in items:
                guide = docs[pages.path("topics/" + item["topic"])]
                self.assertIn(item["summary"], guide)
                self.assertIn(item["summary"], self.cli(item["topic"], False))
                self.assertIn(item["goal"], guide)
                self.assertNotIn("Lennard-Jones", guide)
        with self.assertRaises(SystemExit):
            self.cli("unknown")

    def test_count_original_once_and_take_only_effective_check(self):
        self.add("study", body="## Evidence\nMeasurement\n## Uncertainties\nNot all seasons")
        self.check("self", "study", by="ann")
        self.assertEqual(self.data()["counts"]["unchecked"], 1)
        self.check("partial", "study", fields="coverage: partial\nunchecked: second season")
        d = self.data()
        self.assertEqual(d["counts"]["partial"], 1)
        self.assertEqual(d["rows"][0]["check"]["note"], "second season")
        self.assertEqual(d["rows"][0]["detail"], "Not all seasons")
        self.check("check-of-check", "partial", by="cam")
        self.assertEqual(self.data()["counts"]["full"], 0)
        self.check("whole", "study", by="dan")
        d = self.data()
        self.assertEqual(d["counts"]["full"], 1)
        self.assertEqual(d["counts"]["partial"], 0)
        self.assertEqual(d["rows"][0]["check"]["id"], "whole")
        self.assertNotIn("second season", json.dumps(d))

    def test_incubating_topic_only_in_its_own_area_until_listed(self):
        self.add("newtopic", topic="newtopic", body="## Goals\nStudy a new sample")
        with patch.object(lib.World, "listed", side_effect=lambda t: t != "newtopic"):
            docs = pages.pages(self.snapshot())
            self.assertNotIn("newtopic", docs[pages.path("index")])
            self.assertIn("Study a new sample", docs[pages.path("incubator")])
            self.assertNotIn(pages.path("topics/newtopic"), docs)
            self.assertEqual([r["topic"] for r in self.cli()], ["sky"])
            self.assertEqual(self.cli("newtopic")["goal"], "Study a new sample")
        self.assertIn(pages.path("topics/newtopic"), pages.pages(self.snapshot()))

    def test_counted_disagreement_flags_dependents_then_recheck_releases_them(self):
        self.add("source")
        self.add("derived", "uses: [source]")
        self.check("other", "source", "partly", "disagreement: missing control")
        d = self.data()
        self.assertEqual(d["counts"]["risk"], 2)
        self.assertEqual(d["focus"], "derived")
        self.assertEqual(d["rows"][0]["evidence"]["id"], "source")
        self.assertNotIn("finding", [row["kind"] for row in d["rows"]])
        self.assertIn("missing control", json.dumps(d))
        self.check("redo", "derived", by="cam")
        d = self.data()
        self.assertEqual(d["counts"]["risk"], 1)
        self.assertEqual(d["counts"]["full"], 1)
        self.assertEqual(d["focus"], "source")

    def test_attempt_question_solution_and_check_are_distinct(self):
        self.add("call", body="## Open problems\nConsider the following:\n- What causes refraction?")
        self.add("attempt", "kind: 未得到结论", "## Evidence\nA test\n## Uncertainties\nNo instrument")
        d = self.data()
        self.assertEqual((d["counts"]["attempts"], d["counts"]["open"]), (1, 1))
        self.assertEqual(d["counts"]["unchecked"], 0)
        self.assertEqual(d["focus"], "call")
        self.assertEqual(d["rows"][-1]["detail"], "What causes refraction?")
        self.check("solution", "call", fields="")
        self.check("confirm", "solution", by="cam")
        d = self.data()
        self.assertEqual(d["counts"]["open"], 0)
        self.assertEqual(d["counts"]["full"], 1)
        self.assertIn("No instrument", json.dumps(d))

    def test_past_version_and_replaced_check_cannot_become_new_findings(self):
        self.add("old", title="Obsolete finding")
        self.check("agrees", "old")
        self.check("revision", "agrees", "replaces", "")
        self.check("updated", "old", "replaces", "", by="ann")
        result = self.data()
        self.assertNotIn("Obsolete finding", json.dumps(result))
        self.assertEqual(result["counts"]["unchecked"], 1)
        self.assertEqual(result["counts"]["full"], 0)
        self.assertEqual(result["rows"][0]["id"], "updated")

    def test_withdrawn_hidden_and_closed_results(self):
        self.add("gone", title="Old claim")
        self.add("dependent", "uses: [gone]\nuntil: 2020-01-01")
        self.add("notice", "about: gone\nresult: withdrawn")
        self.add("secret", "hidden: yes")
        self.add("other", topic="other", fields="hidden: yes")
        d = self.data()
        self.assertNotIn("Old claim", json.dumps(d))
        self.assertNotIn("secret", json.dumps(d))
        self.assertEqual(d["counts"]["risk"], 1)
        self.assertEqual(d["focus"], "sky")
        self.assertIsNone(reviews.review(self.snapshot(), "other"))

    def test_stable_finding_and_new_unchecked_finding_both_visible(self):
        self.add("earlier")
        self.check("verified", "earlier")
        self.add("later")
        d = self.data()
        self.assertEqual([r["id"] for r in d["rows"]], ["earlier", "later"])
        self.assertEqual(d["focus"], "later")

    def test_markdown_cannot_create_links_or_markup(self):
        self.add("result", body="## Evidence\nSample\n## Uncertainties\n~~~\nnot public prose\n~~~\n"
                 "[bait](https://example.org) @name <img> | [ordinary]")
        doc = self.cli("sky", False)
        for text in ("https://example.org", "@name", "<img>", "not public prose"):
            self.assertNotIn(text, doc)
        self.assertIn("ordinary", doc)

    def test_crystal_api_retains_detailed_fields_alongside_generic_counts(self):
        self.add("crystals", topic="crystals", body="## Goals\nLower bounds")
        self.add("lj-weighted-centres", topic="crystals")
        r = self.cli("crystals")
        self.assertEqual(r["best"], "-9.109469743212")
        self.assertEqual(r["counts"]["unchecked"], 1)
        self.assertIn("Weighted centres", self.cli("crystals", False))
        self.assertNotIn("best", self.cli("sky"))
