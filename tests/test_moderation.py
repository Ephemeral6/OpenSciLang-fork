"""暂停、停用账号的操作，以及大量投稿时的处理顺序。不访问网络。完整流程见 test_flow 中的 Publish。"""
import re, sys, unittest
from datetime import datetime
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / ".github/scripts"))
import common, moderate, scan, submission  # noqa: E402
import lib  # noqa: E402


class Moderate(unittest.TestCase):
    def setUp(self):
        self.data = {"paused": "", "blocked": {}}
        api = mock.patch.object(moderate, "api", side_effect=lambda path: {"users/Spam": dict(id=77, login="Spam"), "user/77": dict(id=77, login="Spam")}[path])
        self.api = api.start()
        self.addCleanup(api.stop)

    def change(self, *args):
        return moderate.change(self.data, *args, now=datetime(2026, 1, 2))

    def test_pause(self):
        for action, value in (("pause-new", "new"), ("pause-all", "all"), ("resume", "")):
            self.change(action)
            self.assertEqual(self.data["paused"], value)

    def test_block_by_login_or_id(self):
        for account in ("Spam", "@Spam", "77"):
            self.change("block", account, "  重复\n广告 ")
            self.assertEqual(self.data["blocked"], {"77": {"login": "Spam", "at": "2026-01-02", "reason": "重复 广告"}})
            self.api.reset_mock()
            self.change("unblock", account.lower())  # 改名或注销后仍能恢复，不需要查询
            self.api.assert_not_called()
            self.assertEqual(self.data["blocked"], {})

    def test_invalid_input(self):
        for args in (("block", "Spam", " "), ("block", "", "广告"), ("block", "../orgs/x", "广告"), ("unblock", "Spam")):
            with self.assertRaises(SystemExit):
                self.change(*args)
        self.assertEqual(self.data["blocked"], {})

    def test_halted(self):
        world = mock.Mock(trusts=lambda who: who == "id:1")
        for paused, want in (("", (False, False)), ("new", (False, True)), ("all", (True, True))):
            with mock.patch.object(common, "moderation", lambda: {"paused": paused, "blocked": {}}):
                self.assertEqual((common.halted("id:1", world), common.halted("id:2", world)), want)

    def test_file_is_read_each_time(self):
        """暂停后无需重新启动正在运行的检查。"""
        with mock.patch.object(Path, "exists", return_value=True), mock.patch.object(Path, "read_text", side_effect=['{"paused": "all"}', '{"blocked": {"5": {}}}']):
            self.assertEqual(lib.moderation(), {"paused": "all", "blocked": {}})
            self.assertEqual(lib.blocked(), {"id:5"})

    def test_workflow(self):
        """只能手动运行，输入内容经环境变量传入，不拼接到命令中。"""
        text = (ROOT / ".github/workflows/moderate.yml").read_text(encoding="utf-8")
        self.assertEqual(re.findall(r"^  (\w+):$", text.split("permissions:")[0], re.M), ["workflow_dispatch"])
        self.assertNotIn("${{", text.split("run: |")[1].split("\n\n")[0])
        options = re.search(r"options: \[(.+)\]", text)[1].split(", ")
        self.assertEqual(options, [*moderate.PAUSES, "block", "unblock", *moderate.RECORDS])
        self.assertTrue(all(reason in text for reason in lib.REASONS))


class Order(unittest.TestCase):
    def test_accounts_take_turns(self):
        """一个账号的大量投稿不会挤占其他人的检查。"""
        pr = lambda n, login: dict(number=n, title="x", user=dict(login=login, id=n), head=dict(sha=f"{n:040x}"))
        prs = [pr(n, "many") for n in range(1, 81)] + [pr(n, f"new-{n}") for n in (81, 82)]
        seen = []
        def one(pr):
            seen.append(pr["number"])
            return False  # 等待审核的投稿不占用本轮名额
        with mock.patch.object(scan, "pages", return_value=prs), mock.patch.object(scan, "scan", one), mock.patch.object(scan, "reconcile"), \
                mock.patch.object(scan, "RETRY_PR", "80"):
            scan.main()
        self.assertEqual(seen[:4], [80, 1, 81, 82])
        self.assertEqual(len(seen), scan.EACH + 3)

    def test_queue_descriptions(self):
        """GitHub 限制状态说明为 140 个字符。"""
        late = submission.LATE.format("2026-01-02 03:04")
        self.assertEqual([submission.queued(x) for x in (late, submission.PAUSED, "Needs maintainer review", None)], ["2026-01-02 03:04", "", None, None])
        self.assertLessEqual(max(len(late), len(submission.PAUSED)), 140)


if __name__ == "__main__":
    unittest.main()
