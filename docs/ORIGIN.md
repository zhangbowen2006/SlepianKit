# 生态检索、算法出处与许可

## 0.3.0 的实现依据与复核

一月复查了 Mooncakes 的公开接口。`MieMie1231/spectrum` 已有多窗谱和谱线检验，`moonbitstack/moondsp` 已有 DPSS、互谱及相干度。具体版本与比较范围见[一月赛核对记录](JANUARY-RULES.md)。下方 0.2.1 的检索结果只反映十二月的索引快照。

[流式分析包](../pipeline/stream.mbt)复用 0.2.1 已有的采样时钟审计、WAVE 区间读取、DPSS 和谱矩阵估计。新增部分按同一时间原点安排跨块窗口，遇到缺口、时钟超差或任一通道无效时拒绝受影响的窗口，只累计完整窗口。取消时保留已完成的统计和异常记录。算法与宿主接口由项目独立实现，开发中使用了 AI 辅助。

[独立参考程序](../tools/stream_oracle.py)用 NumPy 建立完整时间轴，用 SciPy 的 DPSS 和 CSD 计算入选窗口的谱矩阵。它通过命令行读取 MoonBit 的结果进行比较。实测输入来自 NOAA/NWS/NDBC 41001 号浮标，字段转换和重跑步骤见[浮标观测案例](stream-observations.md)。反复回放同一季度的压力测试单独列为合成负载。[第三方声明](../THIRD_PARTY.md)列出数据条款和离线网页所含的运行库。

## 十二月生态检索（0.2.1 历史记录）

2026-12-11 在本机 Mooncakes 公开索引快照检索了 4394 份模块索引文件，取最新条目的名称、描述和关键词，检索 DPSS、Slepian、Thomson、multitaper、multi-taper、多窗谱和多锥窗。这次检索没有命中。另查看了公开包文档及网页结果。这一检查不覆盖包内未写入元数据的接口、私有库、未发布项目或随后发布的版本。

| 已有实现 | 可复用的已有能力 | SlepianKit 的独立工作或使用理由 |
|---|---|---|
| [MoonSpectrum 0.2.2](https://mooncakes.io/docs/chgttyyr/MoonSpectrum) | MoonBit 的 FFT、信号统计、Hann 等窗与 Welch 估计 | 需要 Welch 时可直接选用它。本项目解决正交集中窗的数值求解、按频点自适应合并以及同窗双路相干度。FFT 是基础依赖，不作为独立创新。 |
| [SciPy DPSS](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.windows.dpss.html) 与 [SciPy CSD](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.csd.html) | Python 环境中成熟的谱分析、带宽参数和单边单位约定 | Python 工程可以直接使用 SciPy。本项目服务已有 MoonBit 程序和无需 Python 的离线 Wasm 装载；SciPy 在本仓库只作为独立验算工具。 |
| [MNE-Python 多窗估计](https://mne.tools/stable/generated/mne.time_frequency.psd_array_multitaper.html) | 成熟的信号处理流水线，提供多种频谱估计参数 | 本版只有对称 L2 窗、实信号和明确的权重约定，不提供 MNE 数据对象或完整接口兼容。 |

老师举例的 Parquet 方向已存在 [mizchi/parquet](https://mooncakes.io/docs/mizchi/parquet)，文档含 Wasm 后端实测。为避免功能高度重合，未把普通 Parquet 读写作为本项目选题。

## 实现来源

- 多窗谱与自适应权重的算法背景见 D. J. Thomson, [Spectrum estimation and harmonic analysis](https://doi.org/10.1109/PROC.1982.12433)。离散长椭球序列的数值定义及参考文献见 [SciPy 的 DPSS 文档](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.windows.dpss.html)。数学算法已有文献，本项目的贡献是所列 MoonBit 实现与部署、检验工作。
- 本库依据数学描述独立实现，没有逐文件翻译 SciPy、MNE 或 LAPACK。Python 检验调用安装好的 [SciPy（BSD-3-Clause）](https://github.com/scipy/scipy/blob/main/LICENSE.txt) 与 [NumPy（BSD-3-Clause）](https://github.com/numpy/numpy/blob/main/LICENSE.txt)。交付物不附带它们的源码或二进制。自适应参考值由仓内 NumPy 公式实现提供，与 SciPy 独立产生的窗和逐窗功率结合。不能表述为 SciPy 提供同名自适应 API。
- 源代码、开发脚本、测试与文档由 AI 辅助开发。合成测试信号由本项目按公开参数、固定种子或公式生成。参考数值可由附带程序重算。文件 `pkg.generated.mbti` 由 MoonBit 生成。离线工作台含 MoonBit 工具链编译产物，标准库相关许可说明见 [随附工具链声明](../THIRD_PARTY.md)。
- NOAA/NOS/CO-OPS 水位数据的来源、署名、日期范围、质量检查、转换方式及复用条件见 [实测案例](noaa.md)。MIT 源码许可不改变第三方数据权利。

## 0.2.0 新增工作的出处

短时傅里叶、窗的能量归一化、CZT 频带采样、多相抽取与插值均为已有方法。本版将这些方法用于同一个采样时钟和单位约定。参考接口有 SciPy 的 [ShortTimeFFT](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.ShortTimeFFT.html)、[ZoomFFT](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.ZoomFFT.html)、[resample_poly](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.resample_poly.html) 与 [Lomb–Scargle](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.lombscargle.html)。MoonBit 实现和独立验证程序分开存放。加权多谐波和线性基线的扩展由 NumPy 最小二乘另外复核。

WAVE 与 BWF 的格式依据、文件支持边界及上游测试文件来源见[录音包说明](../recording/README.md)。多窗谱推断的假设、参考实现以及多重检验方法见[推断说明](../inference/README.md)。阵列部分的共轭方向、矩阵正则项和求解条件见[多通道说明](../multichannel/README.md)。这些都是本版可移植部署和复验工作的组成部分，并非本项目首创的算法。
