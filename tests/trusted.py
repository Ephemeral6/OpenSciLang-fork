"""供测试使用：将所有账号视为可信，使验证直接计入状态；将所有课题视为已审核。这两项由 test_trust 和 test_topics 检查。"""
from unittest import mock


def trust_everyone(case, lib):
    for name in ("trusts", "reviewed"):
        patch = mock.patch.object(lib.World, name, return_value=True)
        patch.start()
        case.addCleanup(patch.stop)
