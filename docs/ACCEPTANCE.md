# SlepianKit 0.2.1 本地验收

本地交付面向 MoonBit 使用者和需要离线分析测量信号的人。最短的检查路径是断网打开 `web/lab.html`，选 NOAA 潮位，逐项切换功率谱、谱线检验和缺测记录。再载入自己的未压缩双声道 WAV，观察切换通道或分析区间后频谱的变化。

| 要验证的问题 | 可复验的证据 | 本版观测 |
|---|---|---|
| 同一套源码可以在哪些后端使用？ | [完整命令与结果](local-run.json)、[独立包消费](consumer-results.json) | 所有目标严格类型检查。Wasm、Wasm GC、JavaScript 各通过 60 个库测试。从实际打包归档中解出模块后，另一个应用导入 10 个公共包，三个后端各通过 13 个测试。 |
| 多窗估计和相干度的单位及共轭符号是否正确？ | [单通道](oracle-results.json)、[双通道](cross-results.json)、[NOAA](noaa-results.json) | 单通道比对 38,366 个功率密度点；复互谱比对 6,315 个频点。NOAA 的 384 个连续实测小时另比对 1,025 个频点。 |
| 改变采样率、时间窗口或输入时钟后还能与独立实现对上吗？ | [频域和时域变换对照](signal-results.json)、[文件与时钟流程](integration-results.json) | 124 条结果序列，共 5,926 个标量比对。时间不齐时显式取连续交集，故意跳过的时间点不会混入分析。另在 384 条 NOAA 观测中人为删除 22 条，保留原时间戳，半日潮带的峰在 1.9425 周期/日。 |
| 谱峰的统计意义能否检验？ | [不确定度和拟合](inference-results.json)、[检验假设](../inference/README.md) | 377 个标量对照。对两个预先选定潮汐频带的 103 个格点整体做 Holm 校正，半日潮带最强候选的校正 p 值约 0.00572，日潮带约 0.299。结果不足以识别独立天文分潮。 |
| 多通道矩阵的结果是否可交叉验证？ | [SciPy CSD 和 NumPy 矩阵运算](multichannel-results.json) | 四组设置、157 个频率格，逐项核对 16,142 个标量，包括互谱的实虚部、偏相干、增益、特征值和方向向量。 |
| 是否只能读项目自己写出的 WAV？ | [录音格式与分窗计算](recording-results.json) | 复核了 11 个构造文件及 SciPy 发行包附带的 8 个上游文件，共对照 954 个样本标量。另有 8 个坏文件被拒绝。双通道 12 个窗口、每窗 129 频点的独立谱对照中，相干度最大绝对误差小于 1.81×10⁻¹⁴。 |
| 浏览器离线时能做什么？ | [新版实验台](lab-results.json)、[单通道 Wasm 工作台](viewer-results.json) | 两个页面均在 Chromium 的本地文件模式下运行，测试期间没有外部请求。双声道 PCM16 试件按声道与时段检出 96、160 和 320 Hz；静音时不报告虚假主峰。 |

## 重跑

安装 MoonBit、Node.js 和 Python，进入仓库根目录执行。独立数值对照依赖已安装的 SciPy 发行包中的测试数据。默认流程可在依赖已备齐后离线完成。

```sh
python -m pip install -r requirements-dev.txt
python tools/verify.py
python tools/source_count.py
```

要重放两个真实浏览器流程，再安装 Python Playwright 并准备可用的 Chromium、Chrome 或 Edge，然后执行 `python tools/verify.py --browser --large-wave --report docs/local-run.json`。全部默认流程 26 项，加入浏览器和真实大文件为 29 项。数值单位和时钟输入的例子见[操作指南](OPERATIONS.md)。初版的历史结果见[0.1.0 记录](ACCEPTANCE-v0.1.0.md)。

## 尚未覆盖

- 文件支持范围以[格式说明](../recording/README.md)为准。RF64 和 BW64 大偏移已用两个逻辑长度超过 4 GiB 的真实稀疏文件复核，包含边界两侧的双声道读取与逐字节切片，见[详细数字](large-wave-results.json)。仍未用数 GiB 的现场实录验证持续读取吞吐，也没有设备硬件在环或硬实时测试。
- 只对 Wasm、Wasm GC 和 JavaScript 作实际运行结论。此机缺少 Windows Native 所需的 C/C++ 构建环境。离线浏览器验证限于 Chromium。
- 源码、工具和文档由 AI 辅助开发。公开 GitHub、线上 CI、Mooncakes 正式上架和参赛者亲自填写申报材料尚未完成。[当期规则及本人应核对的事项](CONTEST.md)另列。本地验收通过不能代替赛事的正式评审。

从干净的 Git 快照复验、独立安装交付包及尚待本人完成的参赛事项，见[本地评审与交付](RELEASE.md)。
