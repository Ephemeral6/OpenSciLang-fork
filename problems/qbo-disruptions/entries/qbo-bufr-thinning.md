---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: ai
at: 20261229-163958
from: qbo-igra-paired-days
uses: [qbo-igra-paired-days, qbo-singapore-layer-lead, qbo-disruptions]
---

# 新加坡 2019-11 的 45 hPa 月均风随选日变号，放宽筛选后取层也能变号

## 研究过程

[月表研究](../entries/qbo-singapore-layer-lead.md)读出新加坡 2019-11 45 hPa 纬向风为 −0.4 m/s。[逐日研究](../entries/qbo-igra-paired-days.md)发现，要求同一天两个时次都有效，可以把 IGRA 的负号变成正号。但其主样本没有一次恰在 45 hPa 报出有效风。如果回到同一批探空的高分辨率报文，这个选日效应还在吗？

我已看过 KIT 的 1990–2025 月表、2015/16 和 2019/20 异常，以及前篇的单次插值结果。先看 NOAA 两套原始资料开头各 64 MiB 的报文头、站号和数组长度，在读新加坡高分辨率风值之前于本地写下筛选与判据，未公开预注册。只问 2019-11的观测敏感性。若严格配对的月均风在固定日期下因压缩取层而变号，或高分辨率和压缩后的结果未能同时随选日变号，就不把主样本的变号主要归于选日。另看 40 hPa、删除连续日及放宽覆盖。按显著层取值、按时间分段和删掉最大偏差次为事后检查。

**资料与测站。**

- [NOAA NCEI 原始高空资料](https://www.ncei.noaa.gov/products/weather-balloon/integrated-global-radiosonde-archive)中由欧洲中期天气预报中心收集的 [2019-11 全球 BUFR 档案](https://www.ncei.noaa.gov/data/ecmwf-global-upper-air-bufr/archive/Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz)。[旧说明](https://www.ncei.noaa.gov/data/ecmwf-global-upper-air-bufr/doc/Upperair-BUFR_ECMWF_doc_c20171005.txt)列出的时段只到 2017 年，实际读了上述后续月包。初查另看 [NWSTG 同月包](https://www.ncei.noaa.gov/data/nws-global-upper-air-bufr/archive/Upperair-BUFR_d201911_c20191211.tar.gz)开头，可见重复转发，未将其并入。
- Durre 等（2016），[IGRA 第 2 版](https://doi.org/10.7289/V5X63K0Q)，[SNM00048698 全期文件](https://www.ncei.noaa.gov/pub/data/igra/data/data-por/SNM00048698-data.txt.zip)，按 [v2.2 格式](https://www.ncei.noaa.gov/pub/data/igra/data/igra2-data-format.txt)取 2019-11。来源均于 2026-12-30（UTC+8）访问。按 [NCEI 使用说明](https://www.ncei.noaa.gov/metadata/geoportal/rest/metadata/item/gov.noaa.ncdc%3AC00975/html)及 [IGRA 数据政策](https://cds.climate.copernicus.eu/licences/igra-data-policy)引用。未确认两套原始观测有统一再分发许可。只附程序和派生统计。
- 这里称新加坡 48698 站。[GRUAN 台站资料](https://www.gruan.org/network/sites/singapore)列出探空台坐标，[站点说明](https://www.gruan.org/data/site-diary/sites/overview?cHash=13ac00aaadaf9d9c3230ba90a1bbf667&tx_gruanjournal_site%5Baction%5D=show&tx_gruanjournal_site%5Bcontroller%5D=Site&tx_gruanjournal_site%5Bsite%5D=16&tx_gruanjournal_site%5Btemp%5D=Site+list)指出探空使用了樟宜机场的编号。BUFR 的首组坐标是 1.34041°N、103.88795°E，末组目录坐标是 1.37°N、103.98°E。前篇的“樟宜”沿用站名，不据此认定在机场放球。

**配对。** 月包有 120 个文件、78970 条报文。选未压缩、单子集、第 3 版 BUFR、首描述符 309052 的高分辨率报文。按首两个数据字段的区号与站号识别，另核对附加段站号。用观测段的放球年月日时分秒（时间意义码 18），配到最近的标称 00 或 12 UTC，限 3 小时内。IGRA 的 `RELTIME` 用距标称时刻最近的日期解释。两边放球时间须相差不超过 5 分钟，月份和日期按标称时次。每个时次恰 1 条候选，无需择一。共 60 对，时间差 0 至 57 秒，IGRA 气压层来源全为 `ncdc-gts`。两种资料代表同一批放球的不同记录。

- 依据 [ecCodes 的 WMO 表 18 序列](https://github.com/ecmwf/eccodes/blob/2.51.0/definitions/bufr/tables/0/wmo/18/sequence.def)及[要素表](https://github.com/ecmwf/eccodes/blob/2.51.0/definitions/bufr/tables/0/wmo/18/element.table)，只读第一重复段 303054 的风，末尾 303051 的切变记录不能与风数组混排。每条要求超过 300 层，实际 1623 至 4254 层。取 20 至 60 hPa 的有效风，31498 层均有位置偏移值。层意义标记用于对照，不作为风的质量等级。
- IGRA 只取 30 至 50 hPa 有压层，按 Pa 读数，100 Pa 为 1 hPa。711 条层的 PFLAG 全为空，表示未做气候限值检查。风向或风速为 −9999、−8888 时剔除，余 551 条有效，未见 −8888。两边都排除缺测、超出 0 至 360 度的风向及负风速。IGRA 风速除以 10，BUFR 解码后已经是 m/s。
- 按从正北顺时针量的来向 $\theta$，先取向东分量 $u=-s\sin(\theta\pi/180)$，正为西风，负为东风。同次同压多值先平均分量。主分析要求 IGRA 在 30 和 50 hPa 都有有效风，且 BUFR 能取到目标和两侧所需值。优先用同压值，否则按最近两个夹住目标的有效气压层对 $u$ 作对数气压线性插值。BUFR 这一步跨度最多 1 hPa。不外推。

**逐次分解。** 令 $F$ 为原分辨率 BUFR 的目标值，$T$ 为只保留与 IGRA 目标插值两端同压的 BUFR 风再插值的值，$I$ 为直接用 IGRA 算出的值。因为只用最近两层，将完整剖面压缩到 IGRA 全部有效气压再插值，在本样本的主比较得到同一个 $T$。于是

$$
I-F=(T-F)+(I-T).
$$

第一项只改变所用气压。第二项保留产品差异，包括同压多值取舍、处理与编码。固定组内先日内等权，再给有效日等权。若双时次日 $n$ 天、均值 $a$，单时次日 $m$ 天、均值 $b$，只留双时次日的均值减原值等于 $m(a-b)/(n+m)$。这在三种资料口径下分别成立。

## 依据

**主比较的变号在原分辨率下仍然存在。** 与前篇相同的 46 次探空在 BUFR 中全都直接报有 45 hPa 有效风，30 次只有一个读数，16 次有两个。IGRA 没有一次恰在此层有风。以下各表均为向东分量，单位 m/s。首行给每日相同权重，第二行给每次放球相同权重。

| 45 hPa 选法 | 天 | 次 | $F$ | $T$ | $I$ | $T-F$ | $I-T$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 全部日 | 30 | 46 | −0.981 | −0.786 | −0.777 | +0.194 | +0.009 |
| 全部次 | 30 | 46 | −0.429 | −0.294 | −0.297 | +0.135 | −0.003 |
| 只看 00 | 26 | 26 | −0.368 | −0.424 | −0.427 | −0.057 | −0.002 |
| 只看 12 | 20 | 20 | −0.509 | −0.123 | −0.128 | +0.386 | −0.005 |
| 双时次日 | 16 | 32 | +0.605 | +0.631 | +0.604 | +0.025 | −0.027 |
| 单时次日 | 14 | 14 | −2.794 | −2.406 | −2.355 | +0.388 | +0.051 |

只保留双时次日，$F,T,I$ 的改变量分别为 +1.586、+1.417、+1.381。三种估计都由负转正。全日等权的取层影响为 +0.194，远小于选日影响。双时次日的相应值又降到 +0.025，说明取层差异也随样本变化。

![新加坡 45 hPa 四种月份口径及 46 次压缩后的风速变化](../files/qbo-bufr-thinning/sampling.png)

**月平均掩盖的单次差异。** 对绝对值先日内平均再跨日平均，$|T-F|$ 为 0.962，$|I-T|$ 为 0.100，$|I-F|$ 为 0.987。不能把三项绝对值当作可加的分解。压缩后 27 次升高、19 次降低，6 次改变符号，其中 5 个日均值也改变符号。$I$ 与 $T$ 在 46 次中符号全同。

- 2019-11-02 00 UTC 的 $F,T,I$ 依次为 +6.799、−0.313、−0.246。30 至 50 hPa 内，BUFR 有 201 个不同有效气压，IGRA 只有两个端点。该次取层差 −7.112，为全月绝对值最大。2019-11-10 12 UTC 的差为 +4.847，方向相反。
- 另取 BUFR 中[标准层、最大风层或显著风层](https://github.com/ecmwf/eccodes/blob/2.51.0/definitions/bufr/tables/0/wmo/18/codetables/8042.table)标记过的气压，仍对该气压的全部有效分量平均。46 次中有 39 次这套气压与 IGRA 有效风层集合完全相同。45 hPa 插值仅在 2 日 00 和 3 日 12 有可见差异。按这些标记选层月均为 −0.510。去掉 2 日 00 后为 −0.802，按 IGRA 压缩为 −0.803，原分辨率为 −1.249。没有确定 2 日未进入 IGRA 的中间层在哪个环节丢失。
- 只取 30、50 hPa 两个 IGRA 风直接插到 45 hPa，得 +3.514。这个极端压缩可以在不变更日期的情况下改变月均符号。实际 IGRA 多数时次还有中间层。

**放宽后的反例。** 放弃两端门槛，只要求在 30 至 50 hPa 内能取到或夹住 45 hPa 并与 BUFR 配对，可补回 10 日 00、19 日 12、22 日 12 三次。全部 49 次日等权的 $F,T,I$ 为 −1.111、−1.023、−1.003。只留 19 个双时次日则为 **−0.197、+0.015、+0.015**。固定这批日子，稀疏取层就能翻转接近零的符号。

19 日 12 在同一压力上混有相隔很久的观测。45 hPa 的 3 条有效风在放球后 4122、5090、5092 秒。按最低有效风气压处的时间中位数 4574 秒分段，早段为 −1.760，晚段为 −2.686。各次都只留到最低有效风气压的时间中位数为止，19 个双时次日的 $F,T,I$ 变为 −0.181、+0.037、+0.015，符号差仍在。主比较的 46 次不受此截取影响。这是时间筛选，未认定每个晚段点的物理状态。

**其他检查。**

- 改用气压线性插值，主样本全日的 $F,T,I$ 为 −0.981、−0.770、−0.761。对重复气压改取报文内第一条或最后一条有效值，主样本全日的 $F$ 分别为 −0.971、−0.991，双时次日均为正。BUFR 端点插值的最大跨度改为 0.3 或 2 hPa 不改变主比较。逐次删连续 5 个日历日，26 种选法的全日 $F$ 为 −2.550 至 +0.061，仅删 21 至 25 日时为正。
- 40 hPa 同 46 次全日的 $F,T,I$ 为 +3.278、+2.788、+2.752。取层影响 −0.490，与 45 hPa 方向相反。只留 16 个双时次日则为 +5.081、+4.641、+4.594。
- 60 次 IGRA 共 551 个有效风层，550 个能在 BUFR 找到同压有效风。例外是 12 日 00 的 50 hPa，不是该次 45 和 40 hPa 的相邻插值层。550 个同压点的分量绝对差平均 0.166。以正东、正西来风、缺值、外推禁令、对数气压直线和有内部低谷的例子检查符号与插值。
- 另写定长字段读取器，按表 18 展开 309052，前 322 位之后用 16 位读主重复数，每层 168 位。与 ecCodes 比较全部 179146 层的放球后时间、意义标记、气压、非坐标位势高度、风向、风速和缺值。数值容差 `1e-7`（各自原单位），均通过。另用余弦和常用对数计算插值，与主输出的 92 个层次配对中三项风速最大绝对差小于 `5e-11`。

**复算。** 下载以上 ECMWF 月包及 IGRA 单站压缩包，保留原名。在[附件目录](../files/qbo-bufr-thinning/stations.py)执行。原月包约 1.53 GB，程序检查整包 SHA-256，IGRA 检查 2019-11 原始记录的 SHA-256。使用 Python 3.12.3、NumPy 1.26.4、ecCodes 及其 Python 接口 2.51.0，画图用 Pillow 和 Matplotlib 字体。

- `stations.py` 读取和配对。`compare.py` 输出 `metadata.csv`（放球、时差、重复层与质量标记）、`profiles.csv`（逐次分量和气压）、`daily.csv`（逐日）、`matched.csv`、`coverage.csv`（匹配及覆盖口径）、`delete.csv`（删日）。对照[前篇表](../files/qbo-igra-paired-days/november.csv)后，IGRA 单次值和有效性均匹配到其显示精度。
- `verify.py` 输出 `bits.csv`（位字段和数值核对）、`same_pressure.csv`（同压差）、`phases.csv` 与 `phase_means.csv`（时间分段及其均值）。`marked.py` 输出 `flags.csv` 和 `flag_summary.csv`（标记取层）。`plot.py` 生成 `sampling.png`。`claim.json` 只核对筛选恒等式，示例使用舍入后的两类日均值。

```sh
python -B compare.py Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz SNM00048698-data.txt.zip ../qbo-igra-paired-days out
python -B verify.py Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz SNM00048698-data.txt.zip out
python -B marked.py Upperair-BUFR_ECMWF_d201911_c20171005.tar.gz SNM00048698-data.txt.zip out
python -B plot.py out sampling.png
```

## 不确定之处

原分辨率只指报文保留的层。BUFR 气压量化至 0.1 hPa，风和气压还可能经过仪器与报文处理。压缩实验不能认定哪套资料更接近真实大气，也不重建缺失的风。标记层可能随实际风廓线变化。放宽后的正号接近零，对编码尤其敏感。两种解码方法共用档案和格式定义。没有分析波动、动量收支、全球代表性或预报能力。

## 待解决

2019-11-02 00 UTC 中间风层的差异，能否追溯到原始传统报文或档案合并步骤？将同一配对方法用于 2019-12 与 2020-01后，45 hPa 的负号能否在选日和取层变化下保留？
