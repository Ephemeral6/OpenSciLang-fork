"""Question attribution, discovery and scientific boundaries on small synthetic worlds."""
import json
import random
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

from trusted import trust_everyone


def setUpModule():
    global lib, frontier
    with patch.object(sys, "path", [str(Path(__file__).resolve().parents[1] / "tools"), *sys.path]):
        import lib
        from community import frontier


class FrontierTest(unittest.TestCase):
    def setUp(self):
        trust_everyone(self, lib)
        self.files = {}
        self.add("sky", question=True)
        self.add("why", question=True, parent="sky")
        self.add("answer", "bob", parent="why", about="why", result="holds")

    def add(self, xid, by="ada", topic="sky", parent="", question=False, **fields):
        head = {"by": by, "at": f"20260101-0000{len(self.files):02d}", "from": parent, **fields}
        meta = "\n".join(f"{key}: {value}" for key, value in head.items())
        body = "## Open problems\nWhat evidence?" if question else "## Evidence\nData\n## Open problems\nNext?"
        self.files[f"problems/{topic}/entries/{xid}.md"] = f"---\n{meta}\n---\n# {xid}\n{body}"

    def view(self):
        w = lib.World(self.files)
        self.assertFalse(w.bad)
        return frontier.Frontier(frontier.Catalog(w, notes={}, today="2026-12-28"))

    def test_placement_is_not_progress_and_citations_are_not_answers(self):
        self.add("test", "cat", parent="sky", about="answer", result="holds", coverage="partial", unchecked="other")
        self.add("again", "dave", parent="sky", about="test", result="holds")
        self.add("side", parent="answer", question=True)
        self.add("different", "eve", parent="side", uses="answer")
        f = self.view()
        t = f.thread("again")
        self.assertEqual(t["question"]["id"], "why")
        self.assertEqual([x["kind"] for x in t["events"]], ["recheck", "check", "answer"])
        self.assertEqual(t["events"][1]["coverage"], "partial")
        self.assertIn("other", t["events"][1]["note"])
        self.assertFalse(f.w.mark("why") == "已解决")
        self.assertEqual([x["id"] for x in t["branches"]], ["side"])
        self.assertEqual([x["id"] for x in t["reuse"]], ["different"])
        self.assertEqual(f.threads["sky"]["events"], [])

    def test_partial_answer_is_progress_not_an_objection(self):
        self.add("part", "cat", parent="why", about="why", result="partly")
        f = self.view()
        row = f.brief("part")
        self.assertTrue(row["progress"])
        self.assertEqual(row["kind"], "progress")
        self.assertIsNone(row["result"])
        self.assertFalse(row["risk"])
        self.assertNotIn("part", f.answers)

    def test_only_an_explicit_return_routes_evidence_back(self):
        self.add("side", parent="answer", question=True)
        self.add("data", "eve", parent="side")
        self.assertEqual(self.view().thread("why")["returns"], [])
        self.add("back", "fred", parent="why", uses="data")
        self.add("other", "cat", parent="sky", about="answer", result="holds", uses="data")
        f = self.view()
        self.assertEqual(f.thread("why")["returns"], [{"source": "data", "record": "back", "branch": "side"}])
        self.assertEqual([x["id"] for x in f.thread("data")["ancestors"]], ["why", "sky"])
        self.assertNotIn("data", f.threads["why"]["events"])
        self.assertEqual(f.thread("sky")["returns"], [])

    def test_overturned_answer_and_self_check_never_promoted(self):
        self.add("self", "bob", parent="why", about="answer", result="holds")
        self.assertEqual(self.view().nodes["self"]["kind"], "excluded")
        self.add("objection", "cat", parent="sky", about="answer", result="partly")
        f = self.view()
        self.assertFalse(f.answers)
        self.assertTrue(f.nodes["answer"]["risk"])
        self.assertEqual(f.nodes["objection"]["kind"], "check")
        self.assertEqual(f.nodes["answer"]["kind"], "contested")

    def test_prior_version_cannot_verify_replacement(self):
        self.add("test", "cat", parent="sky", about="answer", result="holds")
        self.add("new", "bob", parent="why", about="answer", result="replaces")
        f = self.view()
        self.assertEqual(f.nodes["new"]["kind"], "answer")
        self.assertNotIn("answer", f.nodes)
        self.assertTrue(f.nodes["test"]["historical"])
        self.assertIsNone(f.nodes["test"]["target"])
        self.assertEqual(f.nodes["test"]["kind"], "excluded")
        self.assertNotEqual(f.w.mark("why"), "已解决")
        with self.assertRaises(ValueError):
            f.thread("answer")

    def test_withdrawn_hidden_unlisted_and_closed(self):
        self.add("secret", parent="sky", hidden="moderated")
        self.add("drop", "bob", parent="why", about="answer", result="withdrawn")
        self.add("other", topic="other", question=True)
        self.add("expired", parent="sky", question=True, until="2026-12-01")
        with patch.object(lib.World, "listed", lambda w, t: t != "other"):
            f = self.view()
        self.assertEqual(set(f.nodes), {"sky", "why", "expired"})
        self.assertTrue(f.threads["expired"]["closed"])
        self.assertNotIn("expired", {x["id"] for x in f.sample(random.Random(5), 20)})

    def test_different_topics_and_replay(self):
        for name in ("sea", "forest", "valley"):
            self.add(name, topic=name, question=True)
        f = self.view()
        rows = f.sample(random.Random("session"), 4)
        self.assertEqual(rows, f.sample(random.Random("session"), 4))
        self.assertEqual(len({r["topic"] for r in rows}), 4)
        self.assertEqual(len({r["question"] for r in rows}), 4)

    def test_comparison_exposes_uncertainty_without_a_leaderboard(self):
        out = frontier.compare(self.view(), [{"question": "Why?", "test": "a"}, {"question": "why！"}])
        self.assertEqual(out[0]["inspect"][0]["id"], "why")
        self.assertEqual(out[1]["same_as"], [1])
        self.assertIn("impact", out[0]["missing"])
        self.assertNotIn("test", out[0]["missing"])
        self.assertNotIn("score", json.dumps(out))

    def test_unconfirmed_checks_do_not_decide_the_question(self):
        self.add("test", "cat", parent="sky", about="answer", result="holds")
        with patch.object(lib.World, "trusts", lambda w, a: a != "cat"):
            f = self.view()
            self.assertFalse(f.nodes["test"]["counted"])
            self.assertNotEqual(f.w.mark("why"), "已解决")
