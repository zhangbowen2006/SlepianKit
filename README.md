# SlepianKit · MoonBit 离线频谱分析库

一段录音出现了两个峰，两路传感器是否同时测到了同一成分？一段潮位记录缺了几小时，还能直接分析哪些周期？SlepianKit 0.3.0 服务需要在 MoonBit 程序或离线浏览器中回答这类问题的开发者。库能从本地 WAVE 按区间读取多声道样本，根据采样时钟选择算法，返回有单位的功率密度、相干度或经过多重检验校正的谱线。数值核心只依赖 MoonBit 标准库。

**直接试用。** 本地发行包内的 `web/lab.html` 可双击打开。选用实测潮位，分别运行完整记录与缺测分析，也可载入自己的未压缩 WAV 并选声道和时间范围。所有运算在浏览器内完成。使用源码时先运行 `python tools/build_lab.py` 生成页面。该实验台内嵌 MoonBit 编译出的 JavaScript，另一个单通道工作台 `web/viewer.html` 使用 WebAssembly。

| 任务 | 实现 | 可复核的结果 |
|---|---|---|
| 从现场录音截取、校准并分析两路信号 | [WAVE 读写与频谱分析](recording/README.md)，支持 RIFF、RIFX、RF64 和 BW64 的未压缩样本 | [与 SciPy 录音样本及 CSD 的对照](docs/recording-results.json) |
| 区分持续窄带谱线和宽峰，量化估计误差 | [多窗推断](inference/README.md)，支持 Thomson F 检验、Holm 校正、留一窗区间及谐波联合拟合 | [NOAA 实测与独立统计对照](docs/inference-results.json) |
| 评估两路信号的相关性是否受第三路共同输入影响 | [多通道谱矩阵](multichannel/README.md)，支持频带积分、条件相干、传递函数和模态分解 | [矩阵、相位和特征值的逐项对照](docs/multichannel-results.json) |
| 对不规则时间戳估计周期，或按可对齐的连续段比较多个时钟 | [时间序列与时钟接口](irregular/pkg.generated.mbti)，支持浮动基线、线性漂移和加权拟合 | [缺测潮位及独立算法对照](docs/signal-results.json)、[跨包实测](docs/integration-results.json) |
| 跟踪随时间移动的谱峰，或在改变采样率前抑制混叠 | [STFT、逆变换和 Welch](timefreq/pkg.generated.mbti)、[多相重采样](resample/pkg.generated.mbti)、[任意长度 FFT](transform/pkg.generated.mbti) | [与 NumPy 和 SciPy 的逐点对照](docs/signal-results.json) |

[本地评审指南](docs/RELEASE.md)包含三个有预期输出的复验场景和从干净源码交付的方法。[操作指南](docs/OPERATIONS.md)包含命令行输入、单位和可重放示例。[验收记录](docs/ACCEPTANCE.md)区分已验证的部署环境与尚未验证的部分。[规模统计](docs/CODE-SIZE.md)给出初版和新版的同口径结果。

## 五分钟跑起来

安装 [MoonBit 工具链](https://www.moonbitlang.cn/download/)，进入本项目目录，执行以下命令。运行这两个示例不需要 Python 或第三方包。

```sh
moon test --target wasm-gc --deny-warn
moon run cmd/demo
moon run cmd/paired
```

第一个示例回放模拟的振动信号。输入为 256 Hz 等间隔采样，两个分量位于 24 Hz 和 80 Hz，后者在途中增强。四帧的 70–91 Hz 频带功率约为 0.0112、0.0583、0.1922、0.2443，而 15–34 Hz 频带保持在 0.499 附近。两个重叠帧跨过幅度变化，因此读数逐步过渡。

第二个示例对两路同步信号求复互谱。24 Hz 的已知相位差为 −0.6 rad；输出的相位约 −0.584 rad，相干度约 0.998。80 Hz 只加在第一路，这次模拟得到相干度约 0.138。单次读数不能用作因果或故障判断。

## 在自己的程序中调用

先将本库和应用放入同一个 MoonBit 工作区，在应用的模块依赖中声明 `zhangbowen2006/slepiankit@0.3.0`，并在调用端的 `moon.pkg` 中导入 `"zhangbowen2006/slepiankit" @mt`。运行 `python tools/consumer.py` 可看到一个独立模块对本库打包产物的消费验证。当前没有可供下载的 Mooncakes 正式版本。

```moonbit
let windows = @mt.dpss(8, 1.5, 2)
let data = [1.0, 0.0, -1.0, 0.0, 1.0, 0.0, -1.0, 0.0]
let s = @mt.estimate(data, 8.0, windows, 16, Eigen)
let power = s.band_power(0.0, 4.0)
```

以上调用放在允许抛出 `@mt.MTError` 的函数或测试中。频率和输入采样率使用同一时间基准。如果输入以 g 计、采样率以 Hz 计，则密度单位是 g²/Hz，积分后为 g²。完整的类型签名见 [公开接口](pkg.generated.mbti)。

| 入口 | 传入 | 取回 |
|---|---|---|
| `dpss` | 窗长 N、时间半带宽积 NW、窗数 K | 可复用的单位能量窗组及各窗在目标频带内的能量比例 |
| `estimate` | 样本、采样率、窗组、FFT 长度和合并方式 | 单边功率谱、各点近似自由度、自适应迭代状态 |
| `monitor`、`push`、`reset` | 窗长、步长及逐点输入 | 带原始起点的完整帧；中断后可丢弃残帧重新起算 |
| `cross_spectrum` | 两组同时钟样本，至少两个有效窗 | 复互谱实部、虚部及幅值平方相干度；零功率处为 None |
| `band_power` | 频带下界、上界 | 对落入频带的离散谱线求和后乘以频率间距 |

## 在浏览器中处理自己的数据

从源码构建需要 MoonBit 和 Python 3。生成的单个 HTML 可双击离线运行，浏览器中不加载 Python、Node.js、WASI 或远程服务。

```sh
python tools/build_wasm.py
python tools/build_viewer.py
```

打开 `web/viewer.html`，选择内置回放或导入一列等间隔测量值。确认采样率后查看频谱，再导出逐频点结果。批处理或二次开发可使用 [Wasm 适配器](web/engine.mjs)。一个配置持有一个独立 Wasm 实例，反复调用同一配置可复用已经求出的窗组。

## 验证与选题依据

| 想验证的事 | 证据 |
|---|---|
| 特征窗、浓集率和每个频点是否算对 | [SciPy 差分结果](docs/oracle-results.json)，含零信号、奇数长度、32 窗和 8192 点用例 |
| 复互谱方向、端点和无定义值是否正确 | [独立 SciPy CSD 对照](docs/cross-results.json) |
| 能否读取真实观测，且不混淆数据单位 | [NOAA 逐小时水位回放](docs/noaa.md)，384 条公开实测，经时钟检查与全频点对照 |
| 多窗法相对其他估计器有何代价 | [受控方差与谱线宽度实验](docs/tradeoff-results.json)，含 Hann 单窗、Welch 和多窗法 |
| 算法、资源上限及部署差异 | [数值与部署设计](docs/DESIGN.md)、[相邻实现与出处](docs/ORIGIN.md) |
| 本机关联命令及正式提交缺口 | [本地验收记录](docs/ACCEPTANCE.md)、[当期规则核对](docs/CONTEST.md) |

完整本地复验还需要 Node.js 及 Python 数值库。推荐在虚拟环境内安装测试依赖。

```sh
python -m pip install -r requirements-dev.txt
python tools/verify.py
```

## 使用边界

原始单通道多窗入口支持 2–8192 点、最多 32 个窗，FFT 长度须为不小于窗长的 2 的幂且最多 65536。该入口要求有限、等间隔的采样。其他入口各有自己的约束，例如 Welch 支持奇数 FFT 长度。对非等间隔的观测，使用实际时间戳拟合。多时钟对齐只取满足容差的共有采样，重采样需显式调用。流式处理按完整帧计算，会分配工作缓冲区，未验证硬实时性。补零不能提高观测时长所决定的频率分辨能力。频带内的相关性不代表因果，短记录也不足以识别所有相邻分潮。

源代码采用 [MIT 许可证](LICENSE)。实测数据、数学依据及参考实现的出处见 [来源说明](docs/ORIGIN.md)。
