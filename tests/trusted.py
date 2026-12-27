"""供测试使用：将所有账号视为可信，使验证直接计入状态。账号等级由 test_trust 检查。"""
from unittest import mock


def trust_everyone(case, lib):
    patch = mock.patch.object(lib.World, "trusts", return_value=True)
    patch.start()
    case.addCleanup(patch.stop)
