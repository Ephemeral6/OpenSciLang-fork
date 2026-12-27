"""用 SALib 1.5.1 实际流程（sobol 采样 + sobol.analyze）检验 GAIA 表 3 能否由 §2.4 的区间得到。

用法：python salib_run.py   （需 numpy、SALib 1.5.1）
"""
import warnings

import numpy as np
from SALib.analyze import sobol as sobol_an
from SALib.sample import sobol as sobol_sa

warnings.filterwarnings("ignore")
B = np.array([0.0756187, -0.0524219, 0.112095])
C0 = 1.3239
TABLE3 = np.array([0.147, 0.715, 0.138])


def ra(lat_deg, doy):
    phi = np.radians(lat_deg)
    dr = 1 + 0.033 * np.cos(2 * np.pi * doy / 365)
    dec = 0.409 * np.sin(2 * np.pi * doy / 365 - 1.39)
    ws = np.arccos(np.clip(-np.tan(phi) * np.tan(dec), -1, 1))
    return 1440 / np.pi * 0.0820 * dr * (ws * np.sin(phi) * np.sin(dec) + np.cos(phi) * np.cos(dec) * np.sin(ws))


def gaia(t, rh, r):
    return C0 + B[0] * t + B[1] * rh + B[2] * r


LAT = np.linspace(33, 41, 801)
DOY = np.arange(1, 366)
G = ra(LAT[:, None], DOY[None, :])
RA_LO, RA_HI = float(G.min()), float(G.max())

P3 = {"num_vars": 3, "names": ["T", "RH", "Ra"], "bounds": [[1.63, 46.97], [0, 100], [RA_LO, RA_HI]]}
P4 = {"num_vars": 4, "names": ["T", "RH", "lat", "doy"], "bounds": [[1.63, 46.97], [0, 100], [33, 41], [1, 365]]}


def run3(n, seed, second=True):
    X = sobol_sa.sample(P3, n, calc_second_order=second, scramble=True, seed=seed)
    Y = gaia(X[:, 0], X[:, 1], X[:, 2])
    return sobol_an.analyze(P3, Y, calc_second_order=second, print_to_console=False, seed=seed)


def run4(n, seed):
    X = sobol_sa.sample(P4, n, calc_second_order=True, scramble=True, seed=seed)
    Y = gaia(X[:, 0], X[:, 1], ra(X[:, 2], X[:, 3]))
    return sobol_an.analyze(P4, Y, calc_second_order=True, print_to_console=False, seed=seed)


def main():
    import SALib
    from importlib.metadata import version
    print("SALib", version("SALib"), "numpy", np.__version__)
    # 正对照：纯线性函数 y = x1 + 2 x2，x ~ U(0,1)，解析 S = (0.2, 0.8)
    pc = {"num_vars": 2, "names": ["a", "b"], "bounds": [[0, 1], [0, 1]]}
    X = sobol_sa.sample(pc, 4096, calc_second_order=True, scramble=True, seed=1)
    s = sobol_an.analyze(pc, X[:, 0] + 2 * X[:, 1], calc_second_order=True, print_to_console=False, seed=1)
    print("正对照 y=x1+2x2：S1 =", np.round(s["S1"], 3), "（解析 0.2, 0.8）")

    r = run3(2 ** 14, 7)
    print("\n3 输入（Ra 在上下限 %.2f–%.2f 均匀）N=2^14：S1 =" % (RA_LO, RA_HI), np.round(r["S1"], 3),
          "S1_conf =", np.round(r["S1_conf"], 3), "ST =", np.round(r["ST"], 3))
    print("   S2 (T,RH),(T,Ra),(RH,Ra) =", [f"{r['S2'][i, j]:.2e}" for i, j in ((0, 1), (0, 2), (1, 2))])
    r = run4(2 ** 14, 7)
    print("4 输入（T, RH, 纬度, 日序；Ra 在模型内计算）N=2^14：S1 =", np.round(r["S1"], 3),
          "；纬度+日序的总效应 ST =", np.round(r["ST"][2:], 3))
    print("   S2 (lat,doy) =", f"{r['S2'][2, 3]:.3e}")

    # 小样本离散：何种 N 下表 3 落入估计误差
    print("\n小样本离散（3 输入，每个 N 取 200 个种子）：")
    for k in (3, 4, 5, 6, 8, 10):
        n = 2 ** k
        S = np.array([run3(n, sd)["S1"] for sd in range(200)])
        hit = np.mean(np.all(np.abs(S - TABLE3) < 0.02, axis=1))
        hit_rh = np.mean(S[:, 1] >= 0.70)
        print(f"  N={n:5d} 模型调用 {n*8:6d}：S1 均值 {np.round(S.mean(0),3)} 标准差 {np.round(S.std(0),3)}"
              f"；三项都在表 3 ±0.02 内的比例 {hit:.3f}；S_RH≥0.70 的比例 {hit_rh:.3f}")

    # 错误注入：把 T 上限写成 33 °C 时 SALib 应给出 S_T/S_RH ≈ 0.205
    pb = dict(P3, bounds=[[1.63, 33], [0, 100], [RA_LO, RA_HI]])
    X = sobol_sa.sample(pb, 2 ** 14, calc_second_order=True, scramble=True, seed=3)
    s = sobol_an.analyze(pb, gaia(X[:, 0], X[:, 1], X[:, 2]), calc_second_order=True, print_to_console=False, seed=3)
    print("\n注入 T 上限 33 °C：S1 =", np.round(s["S1"], 3), " S_T/S_RH =", round(s["S1"][0] / s["S1"][1], 3))


if __name__ == "__main__":
    main()
