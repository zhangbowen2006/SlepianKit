# 多窗谱的不确定度、谱线检验与联合拟合

一段频谱可以有能量峰，却没有足够证据表明峰内有稳定的正弦分量。这里提供两步分析。先比较不同正交窗下复系数的变化，报告谱估计的不确定度并检验候选频带；需要还原周期分量时，再用原始时序联合拟合候选频率的正弦和余弦，返回剩余信号。

## 开始

调用模块在 `moon.pkg` 中引入 `zhangbowen2006/slepiankit` 和 `zhangbowen2006/slepiankit/inference`。以下片段可放在允许抛出 `@mt.MTError` 的函数中。采样率为每秒样本数时，频率单位是 Hz。

```moonbit
let plan = @mt.EigenPlan::new(@mt.dpss(x.length(), 3.0, 5), 128.0, 256)
let state = plan.transform(x, demean=true)
let psd = @inf.jackknife_psd(state, confidence=0.95)
let grid = @inf.line_test(state)
let lines = grid.select_lines(16.0, 32.0, alpha=0.05, correction=Holm)
let extracted = @inf.synthesize_lines(lines, 128.0, 0, x.length())
```

`EigenPlan` 验证并保存窗组的副本。重复分析使用同一个 plan，两路输入按同一采样时钟对齐。`plan.transform` 实际调用库内的 FFT 数值核心。公开的 `state.bin` 是未作单双边幅值换算的复系数副本，物理单位的系数为该值乘 `2^state.scale_exponent`。浓集率和窗的直流增益分别可由 `plan.ratios()` 与 `plan.gains()` 取得。持有每窗的复系数需要 O(K·NFFT) 存储。

## 哪个输出能回答什么问题

| 入口 | 可以解释的量 | 前提与缺失值 |
|---|---|---|
| `density_intervals` | 输入单边功率谱及其等效自由度对应的逐频卡方近似区间 | 需要局部平稳的随机过程；端点应使用实系数自由度。该区间不能保证整条频轴同时覆盖。 |
| `jackknife_psd` | 等权谱估计、对数谱标准误、Jackknife 对数偏差、Student 区间 | 至少三窗。依次删除一个窗并对剩余窗的平均功率取对数。整频点功率为零或某次删除使功率为零，返回 None。 |
| `jackknife_cross` | 等权幅值平方相干度、其 Fisher 变换近似区间、相位区间及零相干的 p 值 | 要求相同的窗值、顺序、采样率、记录长度、FFT 网格及去均值设置。接近完全相干时 Fisher 区间无法稳定计算。实频端点省略相位区间。 |
| `line_test` | 每格正弦分量的复振幅、峰幅、相位、F 统计量和原始 p 值 | 假设局部背景谱平滑、各窗系数近似独立高斯。采样窗口若不足以把正负频率副本分开，内部格的复数模型只是近似；DC 去均值后的统计量不宜按标准零假设直接解读。 |
| `select_lines` | 给定频带的校正显著性与连续命中段的代表频点 | 测试族取指定频带内的**全部**格点。可选 Holm、Bonferroni、BH、BY 或未校正；BH 需要独立或适当的正相关假设，Holm/BY 不要求格点相互独立。 |
| `fit_harmonics`、`refine_harmonics` | 从原时序联合分离指定的正弦线和可选基线，得到残差与拟合误差 | 支持非整频格、常数或线性基线。固定频率下给出线性系数的标准误，假设残差独立且同方差。频率选择本身的不确定度未包括。 |

要把检验扩展到多个频带，可收集各带所有原始 p 值，一次调用 `adjust_pvalues`。不应先挑出全频谱最显眼的几个格点，再只对这几个格点做多重检验校正。

## NOAA 实测检验

[本库的 NOAA 旧金山潮位记录](../docs/noaa.md)包含 384 个逐小时观测。复验中沿用该案例预先规定的日潮与半日潮区间，对总共 103 个格点一起做 Holm 校正。NW=2.5，4 个窗，NFFT=2048。各频带由原始 p 值最小的格点代表，结果在下表中保留有限位数。

| 频带（周/日） | 跨窗谱线检验格点（周/日） | 峰幅（米） | 原始 p | 联合校正 p |
|---|---:|---:|---:|---:|
| 0.7–1.3 | 0.99609 | 0.494 | 0.00299 | 0.299 |
| 1.65–2.25 | 1.94531 | 0.493 | 0.0000556 | 0.00572 |

这与单看功率最大的频率格给出的信息不同。在所用的检验模型和 5% 阈值下，半日潮带内有一个候选谱线通过校正，日潮带内最强候选未通过。该结果不支持“日潮带没有能量”，也不能用短观测给出各分潮的独立振幅。全部数字同时由实际 MoonBit Wasm-GC 程序与 Python 独立实现比对。

## 数值约定与限制

- Thomson 线检验将窗的直流增益作为解释变量，在同一频率上向复系数拟合共同振幅。内部格的 F 自由度为 (2, 2K−2)，DC/Nyquist 为 (1,K−1)。内部正频率的峰幅为复振幅模长的两倍。谱线合成使用与记录起点相同的时间原点。
- Jackknife 在每次删除后重新组成谱；方差使用 (K−1)/K 乘留一估计对其均值的离差平方和。相干幅度以 atanh(sqrt(MSC)) 作为变换。相位围绕全估计局部展开；角区间宽度达整圆时没有可用的相位约束。相位使用 conj(X)Y 的符号约定。
- 拟合算法使用带列主元的 Householder QR，避免组成会平方条件数的正规方程。设计列近共线时抛错。返回的 `diagonal_ratio` 是 QR 对角线诊断量，不能当成精确条件数。精调在互不相交的窄带内轮流固定其他频率、联合重拟合线性系数；搜索是局部的，检查 `RefinedFit.converged` 与残差。支持一次 1–8 个精调频带，每带跨度最多四个 Fs/N。
- 卡方与 Student 参考分布的自由度支持 1–8192，Student 双侧置信水平支持 [1e−12,1)。连续频点相关、背景有色、选择后再估计参数等因素均影响实际覆盖率，数值对齐不能证明给定实测记录的假设成立。
- 此包不做在线设备诊断或自动删除原始测量。拟合、残差和区间都作为独立结果返回。

## 复验与出处

```sh
moon test inference --target wasm-gc --deny-warn
python tools/inference_oracle.py --report docs/inference-results.json
```

测试参照包括 [SciPy 分布函数](https://docs.scipy.org/doc/scipy/reference/stats.html)、[BH/BY](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.false_discovery_control.html)、[SciPy DPSS](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.windows.dpss.html)、NumPy FFT/最小二乘和 SciPy 非线性最小二乘。固定种子、对比数、误差与 NOAA 数据结果见[实跑记录](../docs/inference-results.json)。统计方法背景见 Thomson 的 [Spectrum estimation and harmonic analysis](https://doi.org/10.1109/PROC.1982.12433)。MoonBit 代码按数学定义实现，运行时不包含这些 Python 依赖。
