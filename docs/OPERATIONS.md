# SlepianKit 本地操作指南

先确认观测的时间单位与采样方式。未压缩 WAV 自带标称采样率，逐小时潮位通常以周/日表示频率，多台仪器同步采集还要核对各自的实际时刻。下面三组操作都从项目根目录运行。

## 构建并调用 JSON 命令行

需要 MoonBit 工具链和 Node.js。项目 CI 使用 Node.js 24。读取已有 JSON 和 WAV 不依赖 Python。先构建分析模块及本地录音读取模块。

```sh
moon build --target js --release analysisio
moon build --target js --release tools/recording_host
node tools/analyze.mjs examples/jobs/clocks.json
```

也可以将一个 UTF-8 JSON 对象送入标准输入。在 PowerShell 中运行 `Get-Content -Raw examples/jobs/clocks.json | node tools/analyze.mjs`。标准输出是一个 JSON 结果，失败时错误送往标准错误，进程退出码为 1。代码中直接调用 `analysisio.analyze` 会收到带 `ok` 的 JSON 外层，命令行已将它解开。

| 想得到的结果 | 操作及输入 |
| --- | --- |
| 等间隔单路记录的多窗功率谱 | `multitaper` 接收 `samples, fs`，可指定 `nw, k, nfft, weighting, confidence`。返回的 `density, lower, upper` 与 `frequencies` 按格点对应，区间是逐点区间。 |
| 找窄带确定性成分 | `lines` 接收同样的样本与采样率，以及检验频带 `low, high`、显著性水平 `alpha`。单次调用在所选频带内实施 Holm 校正，空的 `lines` 表示没有通过阈值的候选。 |
| 等间隔长记录的分窗谱 | `welch` 接收 `samples, fs, frame, hop, nfft`。输出包含实际完整窗数 `segments` 和末尾未用样本数 `discarded_tail`。 |
| 不等间隔单路记录的候选周期 | `irregular` 使用逐点 `times, samples` 和预先指定的 `frequencies`，可带 `weights`。时间以秒计时，频率用 Hz。输出的 `power` 是相对于基线模型的拟合改善程度，与功率谱密度单位不同。 |

### 输入约束与结果单位

命令行接收 UTF-8 JSON；文件和标准输入的上限均为 32 MiB。重复键、未知字段、与操作无关的字段，以及带小数的帧号和 FFT 点数都会报错。WAV 任务使用文件头采样率。单次文件请求最多 1,048,576 帧；其中 `conditional`、`lines`、`multitaper` 依赖 DPSS，每段最多 8,192 帧。只有基于数值数组的 `conditional` 才能传多台仪器的独立时间轴。

- `resample` 使用有理比 `up/down`。如果输入给出了 `fs`（WAV 自动提供），结果同时包含 `input_fs` 和 `output_fs`。例如 256 Hz 的 417 帧以 3/2 倍重采样，输出为 384 Hz、626 帧。没有输入采样率时，两个采样率均为 null。JSON 的单次输出最多 1,048,576 点，更长的序列可使用 MoonBit 的流式重采样接口。
- `ridge` 在闭区间 [low, high] 内寻找随时间变化的主频。偶数 FFT 可包括 Nyquist 频点；奇数 FFT 也允许将 high 设为采样率的一半，实际选取最高可用频率格。没有可测功率的时段在 JSON 的 `frequencies` 和 `bins` 对应位置返回 null，邻段仍然保留。多通道频带积分的半开区间约定见[多通道说明](../multichannel/README.md)。

## 从 WAV 文件取一段数据

下面用 Python 标准库生成可复验的 100 Hz 人工测试音。这条命令会在构建目录写入 256 帧单声道 16 位 PCM，采样率为 800 Hz。若已有实测录音，可跳过生成，在[示例任务](../examples/jobs/wav-welch.json)的副本里替换路径、帧区间和声道。

```sh
python -c "import math, struct, wave; w=wave.open('_build/guide-tone.wav','wb'); w.setparams((1,2,800,0,'NONE','')); w.writeframes(b''.join(struct.pack('<h',round(12000*math.sin(2*math.pi*100*i/800))) for i in range(256))); w.close()"
node tools/recording_cli.mjs _build/guide-tone.wav
node tools/analyze.mjs examples/jobs/wav-welch.json
```

第一条 Node 命令读出录音目录，检查 `frames, rate, channels` 后再取数据。第二条命令选取自第 0 帧开始的 256 帧及第 0 声道，用 64 帧 Hann 窗、32 帧步长和 128 点 FFT 计算 Welch 密度。以下命令只显示峰值和使用了多少帧窗。

```sh
node tools/analyze.mjs examples/jobs/wav-welch.json | python -c "import json,sys; s=json.load(sys.stdin); p=s['density']; print('peak_hz',s['frequencies'][p.index(max(p))],'segments',s['segments'],'discarded_tail',s['discarded_tail'])"
```

预期输出 `peak_hz 100 segments 7 discarded_tail 0`。自有录音的峰值和幅度由观测决定，换算为加速度或声压等物理量需要仪器校准信息。

- 文件任务的 `recording.path` 相对任务 JSON 的目录解析。从标准输入读取任务时，路径相对 Node 的工作目录解析。
- `start` 和 `count` 的单位为样本帧，声道索引从 0 起算。单次任务需指定 1 至 1,048,576 帧，且整段位于文件内。一般操作选择一个声道，`conditional` 可以按给定顺序选择多声道。后者的 `x_channel, y_channel, controls` 索引对应选出的数组顺序。
- 文件任务由 WAV 提供采样率和样本，不再传顶层 `fs, times, samples, channels`。支持范围、压缩格式限制、以块读取长录音的方法见[录音包](../recording/README.md)。

## 核对两台仪器的时间轴

[时钟任务](../examples/jobs/clocks.json)中，两路都标称 10 Hz，公用时刻原点为 0 秒。单路观测偏离最近标称时刻最多允许 20 ms，同一格点上两路实测时刻之差最多允许 10 ms。第二路缺少 0.2 秒这一格，在 0.4 秒这一格两路又相差 16 ms。

```sh
node tools/analyze.mjs examples/jobs/clocks.json
```

| 共同连续段 | 起始格点 `first_tick` | 长度 `length` | 各路原始起始行 `starts` |
| --- | ---: | ---: | --- |
| 0 | 0 | 2 | [0, 0] |
| 1 | 3 | 1 | [3, 2] |
| 2 | 5 | 4 | [5, 4] |

共有 7 个格点匹配，`skew_rejected` 为 1，`channel_unmatched` 为 [2, 1]。起始格点在 JSON 中写为字符串，以保留 64 位整数精度。各源行和段号从 0 起算。工具保留原样本，按缺口断段，不插值，也不把前后两段拼进同一个分析窗。同路两条观测映射到同一格点时会报错。

处理真实多通道数据时，先检查这些段是否足以支撑所选分析窗长和频率分辨率。要在某段上计算指定频带的条件相干，可在 `conditional` 任务内同时提供 `channels, time_axes, epoch, fs, tolerance, max_skew, run, controls, low, high`。各路的时间数组与数据数组需逐点对应，`run` 选用上述输出的段号。此例最长只有四点，供核对索引用，不足以支撑默认的六窗谱估计。对真正不规则的单路序列，可直接用上表的 `irregular` 保留真实时刻。

## 复验 NOAA 旧金山潮位

真实观测保存在[逐小时 CSV](../examples/noaa-9414290-hourly.csv)。其 384 条记录覆盖 UTC 2023-01-01 00:00 至 2023-01-16 23:00，列为 `time_utc,height_m`，水位单位是相对 MLLW 的米。在本地参考环境安装 `requirements-dev.txt` 中的 NumPy 和 SciPy 后运行。

```sh
python tools/build_wasm.py
python tools/noaa_demo.py --report _build/noaa-check.json
```

回放逐行检查小时步进与有限水位，调用实际 Wasm 模块，对每个谱点与 SciPy 独立计算的结果进行比较。无需访问网络。若已从[原始数据链接](noaa.md)下载对应 NOAA 应答，增加 `--source-json observations.json` 可同时核对站号、质量标志、全部时间戳与水位。随库 CSV 已省略标志列。

也可在校验后将同一批观测直接交给新 JSON 命令行。这里每小时一条样本，`fs=24` 表示样本/日，输出频率的单位是周/日。

```sh
python -c "import csv,json; rows=csv.DictReader(open('examples/noaa-9414290-hourly.csv', encoding='utf-8')); print(json.dumps(dict(operation='multitaper',fs=24,nw=2.5,k=4,nfft=2048,weighting='eigen',samples=[float(r['height_m']) for r in rows])))" | node tools/analyze.mjs | python -c "import json,sys; s=json.load(sys.stdin); print([max((p,f) for p,f in zip(s['density'],s['frequencies']) if lo<=f<=hi)[1] for lo,hi in [(0.7,1.3),(1.65,2.25)]])"
```

在预定日潮、半日潮频带内，峰值分别位于 1.03125 和 1.91015625 周/日，对应约 23.27 和 12.56 小时。16 天记录配合 `NW=2.5` 的多窗谱半带宽是 0.15625 周/日，补零到 2048 点使网格更密，不提高分辨相邻分潮的能力。宽频带内总能量和单条窄谱线是两种问题，后者的复核见[推断报告](inference-results.json)。这组结果不能用于辨认所有天文分潮、潮高预报或导航。
