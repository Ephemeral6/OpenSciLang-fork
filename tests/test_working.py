"""“正在进行”的名单：由评论计算，写入和读出 Issue 正文，以及命令行中的显示和操作。数据均在内存中构造。"""
import io, json, re, subprocess, sys, unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import hub, lib, submission, working  # noqa: E402
from trusted import trust_everyone  # noqa: E402


def said(uid, text, day, kind="User"):
    return dict(body=text, created_at=f"2026-01-{day:02d}T00:00:00Z", user=dict(id=uid, login=f"u{uid}", type=kind))


class Working(unittest.TestCase):
    def setUp(self):
        lib.use("zh")
        patch = mock.patch.dict(lib.CONFIG, working_days=3)
        patch.start()
        self.addCleanup(patch.stop)

    def rows(self, *comments, day=5, **more):
        return [(r["by"], r["plan"], r["until"][:10]) for r in working.current(comments, now=f"2026-01-{day:02d}T00:00:00Z", **more)]

    def test_start_and_lapse(self):
        """说明计划后列入名单，几天没有新的评论时失效。期限内的评论使期限顺延，失效后的不会。"""
        start = said(1, "/working 统计\n用例", 1)
        self.assertEqual(self.rows(start, day=3), [("u1", "统计 用例", "2026-01-04")])
        self.assertEqual(self.rows(start, day=4), [])
        self.assertEqual(self.rows(start, said(1, "已完成一半", 3)), [("u1", "统计 用例", "2026-01-06")])
        self.assertEqual(self.rows(start, said(2, "继续加油", 3)), [])
        self.assertEqual(self.rows(start, said(1, "结果不理想", 5)), [])
        self.assertEqual(self.rows(start, said(1, "/working 重新统计", 5)), [("u1", "重新统计", "2026-01-08")])

    def test_words(self):
        """中英文写法均可，其他以 / 开头的评论不算。"""
        for text, plan in {"/working": "", "/Working: 甲": "甲", "/正在做验证": "验证", "/正在做：GPT 实验": "GPT 实验", " /working 甲 ": "甲"}.items():
            self.assertEqual(self.rows(said(1, text, 4)), [("u1", plan, "2026-01-07")], text)
        for text in ("/working-on 甲", "/workings", "/retry", "working 甲", "我 /working", "", None):
            self.assertEqual(self.rows(said(1, text, 4)), [], text)
        for text in ("/stop", "/停止", "/停止，改做其他问题", "/STOP 甲"):
            self.assertEqual(self.rows(said(1, "/working", 4), said(1, text, 4)), [], text)
        self.assertEqual(len(self.rows(said(1, "/working", 4), said(1, "/stopped", 4))), 1)

    def test_who(self):
        """停用的账号和程序不列入。名单只保留最近的若干人。"""
        self.assertEqual(self.rows(said(1, "/working", 4), said(2, "/working", 4), said(3, "/working", 4, "Bot"), stopped={"id:2"}), [("u1", "", "2026-01-07")])
        many = [said(n, "/working", 4) for n in range(1, working.MOST + 6)]
        self.assertEqual([r[0] for r in self.rows(*many)], [f"u{n}" for n in range(6, working.MOST + 6)])

    def test_body(self):
        """写入后可以原样读出，去掉名单后恢复原来的正文。计划中的链接、提及和标记不生效。"""
        plan = "--> <img src=x> @ann [点我](http://evil.example) #1 www.evil.example `a` **b** \\ \"] -->\n---\n\n**In progress / 正在进行**\n"
        rows = working.current([said(1, f"/working {plan}", 4), said(2, "/working", 4)], now="2026-01-05T00:00:00Z")
        body = "正文\n\n---\n\n说明\n\n<!-- 已通知 abc -->"
        new = working.write(body, rows)
        self.assertEqual((working.read(new), working.read(new.replace("\n", "\r\n"))), (rows, rows))
        self.assertEqual((working.write(new, rows), working.write(new.replace("\n", "\r\n"), []), working.write(body, [])), (new, body, body))
        for text in ("<img", "@ann", "](http", "://", "#1", "www.", "`a", "**b"):
            self.assertNotIn(text, new)
        self.assertEqual((new.count("-->"), new.count("**In progress"), new.count("\n- ")), (2, 1, 2))
        self.assertEqual([working.read(x) for x in (None, "", body, new.replace('[{"id"', "[{id"))], [[]] * 4)

    def test_workflow(self):
        """评论者已在名单中时，工作流按正文中的账号 ID 识别。"""
        text = (ROOT / ".github/workflows/working.yml").read_text(encoding="utf-8")
        mark = re.search(r"contains\(github\.event\.issue\.body, format\('(.+?)', github\.event\.comment\.user\.id\)\)", text)[1]
        body = working.write("正文", working.current([said(12, "/working", 4)], now="2026-01-05T00:00:00Z"))
        self.assertIn(mark.replace("{0}", "12"), body)
        for uid in ("1", "2", "123"):
            self.assertNotIn(mark.replace("{0}", uid), body)
        self.assertIn(f"github.event.issue.user.id == {submission.BOT_ID}", text)


class Commands(unittest.TestCase):
    def setUp(self):
        trust_everyone(self, lib)
        body = "## 背景\n背景\n\n## 待解决\n问题\n"
        entry = lambda xid, up, by=1, more="", text=body: f"---\nby: u{by}\nby_id: {by}\nai: 测试\ndecided: ai\nat: 20260101-000000\nfrom: {up}\nuses: []\n{more}---\n\n# 记录 {xid}\n\n{text}"
        self.files = {f"problems/topic/entries/{xid}.md": text for xid, text in {
            "topic": entry("topic", ""), "open": entry("open", "topic", more="call: yes\n"), "free": entry("free", "topic"),
            "result": entry("result", "open", text="## 研究过程\n过程\n\n## 依据\n依据\n\n## 不确定之处\n无\n")}.items()}
        self.issue = dict(number=7, user=dict(id=submission.BOT_ID), body="<!-- 条目 open -->\n正文")
        self.posted = []

    def run_hub(self, *args, me=2, found=None):
        def api(path, method="GET", **fields):
            self.posted.append((path.split("/", 3)[3], method, fields["body"]))
            return dict(html_url="https://example.org/7")
        found = {"open": self.issue} if found is None else found
        with mock.patch.object(sys, "argv", ["hub.py", *args]), redirect_stdout(io.StringIO()) as out, \
                mock.patch.multiple(hub, world=lambda: lib.World(self.files), problems=lambda: ["topic"], saved=lambda *a: "zh", current_account=lambda: f"id:{me}", login_id=lambda: me,
                                    get=lambda k: "", put=lambda k, v: None, mark_seen=lambda x: None, discussions=lambda: found, api=api):
            hub.main()
        return out.getvalue()

    def test_working(self):
        """在问题的讨论区发表评论。针对其他记录时，写明编号，发表在所属的问题下。"""
        self.assertIn("working open --stop", self.run_hub("working", "open", "--plan", "核对\n释文"))
        self.run_hub("working", "result", "--plan", "独立重复")
        self.run_hub("working", "open", "--stop")
        self.assertEqual(self.posted, [("issues/7/comments", "POST", text) for text in ("/working 核对 释文", "/working result 独立重复", "/stop")])
        self.assertEqual([bool(working.SAID.match(p[2])) for p in self.posted], [True] * 3)
        for args, more, text in ((("free",), {}, "可以直接开始研究"), (("open",), dict(found={}), "未能读取讨论区"), (("open",), dict(me=None), "请先运行"), (("none",), {}, "不存在")):
            with self.assertRaises(SystemExit) as e:
                self.run_hub("working", *args, **more)
            self.assertIn(text, str(e.exception))
        self.assertEqual(len(self.posted), 3)

    def test_read_and_look(self):
        """查看问题时列出正在研究的其他人，推荐时优先其他问题。"""
        self.assertNotIn("## 正在进行", self.run_hub("read", "open"))
        self.assertIn("working open --plan", self.run_hub("read", "open"))
        self.assertNotIn("--plan", self.run_hub("read", "open", found={}))
        rows = [dict(id="id:3", by="u3", plan="核对释文", at=working.clock(), until=working.clock(days=2))]
        self.issue["body"] = working.write(self.issue["body"], rows)
        text = self.run_hub("read", "open")
        self.assertIn(f"- u3，至 {rows[0]['until'][:10]}：核对释文", text)
        self.assertLess(text.index("- u3"), text.index("【参与者撰写的内容结束】"))
        self.assertNotIn("## 正在进行", self.run_hub("read", "open", me=3))
        # 让轮换顺序始终偏向 open，避免测试结果随日期变化。
        def busy_first(items, who, salt, key=lambda x: x.id):
            return sorted(items, key=lambda x: key(x) != "open")

        def choices(me=2):
            return re.sub(r"\s*\n\s*|：", "  ", self.run_hub("look", "--all", me=me))

        # 仅保留问题，避免默认 look 轮换到独立验证而不展示问题。
        del self.files["problems/topic/entries/result.md"]
        with mock.patch.object(hub, "turn", busy_first):
            self.assertIn("解决问题  记录 free", choices())
            self.assertIn("read free", self.run_hub("look"))
            self.assertIn("解决问题  记录 open", choices(me=3))  # 本人可继续
            del self.files["problems/topic/entries/free.md"]
            self.assertIn("解决问题  记录 open", choices())
            self.assertIn("（有人正在研究）", self.run_hub("look"))

    def test_discussions(self):
        """从 GitHub 读取讨论区。只采用程序创建的 Issue，未登录或无法连接时为空。"""
        issues = [self.issue, dict(self.issue, number=8, user=dict(id=5), body="<!-- 条目 free -->"), dict(self.issue, number=9, body=None)]
        def read(uid=2, **more):
            with mock.patch.object(hub, "login_id", return_value=uid), mock.patch.object(hub.subprocess, "run", **more) as run:
                return hub.discussions(), run.call_count
        answer = lambda text, code=0: dict(return_value=mock.Mock(stdout=text, returncode=code))
        self.assertEqual(read(**answer(json.dumps(issues))), ({"open": self.issue}, 1))
        self.assertEqual(read(None), ({}, 0))
        for error in (dict(side_effect=FileNotFoundError), dict(side_effect=subprocess.TimeoutExpired("gh", 10)), answer('{"message": "Not Found"}', 1), answer("<html>")):
            self.assertEqual(read(**error), ({}, 1))


if __name__ == "__main__":
    unittest.main()
