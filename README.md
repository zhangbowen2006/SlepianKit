# SlepianKit 0.3.0 · MoonBit 多通道频谱分析

海上浮标每十分钟上报一次风速、气压和气温。三个月里缺了 73 个时刻，另有 17 行读数不完整。把剩余数据直接拼接会改变时间间隔，分别清理各列还可能把不同时刻的读数配成一对。SlepianKit 按原始时钟逐块审计三路信号，只对所有通道都连续有效的完整窗口计算复谱矩阵，同时给出拒绝原因和位置。

**[下载单文件演示](https://github.com/zhangbowen2006/SlepianKit/releases/download/v0.3.0/SlepianKit-0.3.0-stream.html)**，保存后用 Chromium 断网打开。选择 37 行或 256 行分块，核对 154 个有效窗、47 个拒绝窗，展开异常记录核对 UTC 时间，导出 JSON。页面自带季度观测和 MoonBit 编译的计算程序。

[发行包与完整回执](https://github.com/zhangbowen2006/SlepianKit/releases/tag/v0.3.0) · [验收清单](docs/ACCEPTANCE.md) · [工作流](https://github.com/zhangbowen2006/SlepianKit/actions/workflows/verify.yml) · [分块 API](pipeline/README.md) · [数据来源与许可](THIRD_PARTY.md)

## 在自己的 MoonBit 应用里使用

库只依赖 MoonBit 标准库。已验证工具链为 **1.0.0-rc3+59b6157b9**，运行目标为 JS、Wasm、Wasm GC。在应用根目录执行安装命令，向调用包的 `moon.pkg` 添加下列导入。

```sh
moon add zhangbowen2006/slepiankit@0.3.0
```

```moonbit
import {
  "zhangbowen2006/slepiankit/pipeline" @pipe,
} for "test"
```

将以下代码保存为 `stream_test.mbt`，运行 `moon test --target wasm-gc`。两路合成信号的幅度比为 2，故第 2 格功率比应为 4。这个用例也在[独立包消费测试](tools/consumer.py)中运行。

```moonbit
test "two overlapping windows" {
  let x = [1.0, 0.5, -1.0, 0.0, 0.5, 0.0, -0.5, 0.0, 1.0, 0.5, -1.0, 0.0]
  let y = x.map(value => 2.0 * value)
  let p = @pipe.open_stream(2, 16.0, 8, 4, 8, 2.0, 3, max_block=12)
  p.push_ticks(0L, [x, y])
  let r = p.finish()
  assert_eq(r.report.accepted, 2L)
  guard r.spectrum is Some(s) else { fail("missing spectrum") }
  let pair = s.pair(2, 0, 1)
  assert_true((pair.auto_y / pair.auto_x - 4.0).abs() < 1.0e-12)
}
```

## 从源码复现三个场景

在仓库根目录运行。准备 Python 3.13、Node.js 24 和 Windows 或 Linux x86-64。第一步下载并校验[锁定的 SDK 和标准库](docs/TOOLCHAIN.md)，之后 `--offline` 只禁止启动器再次下载 SDK。三个场景均使用随库输入或本地生成的文件。

```sh
python tools/toolchain.py
python tools/toolchain.py --offline -- moon build --release --target js --deny-warn
```

### 1. 浮标遥测中断后，哪些窗口仍可参与估计

```sh
node tools/stream.mjs examples/ndbc-41001-2023-q2.csv --fs 0.0016666666666666668 --epoch 1680307200 --frame 256 --hop 64 --nfft 256 --nw 2.5 --k 4 --block 37 --expected-ticks 13104
```

[NOAA NDBC 41001 实测](docs/stream-observations.md)覆盖 2023 年第二季度的 13,031 行。输出 `report.accepted=154`、`rejected_gap=15`、`rejected_invalid=32`、`tail=48`，六对自谱及互谱各 129 格。把 `--block` 改成 1、256 或 1021，谱值逐项相等。安装数值依赖后可运行 `python tools/toolchain.py --offline -- python tools/stream_oracle.py`，用独立 NumPy 时间轴和 SciPy DPSS、CSD 核对每次输出的 1,548 个标量。[误差、耗时与峰值内存](docs/stream-results.json)按块大小列出。

### 2. 检测采集时钟和坏值，安全中止或收尾

```sh
python tools/toolchain.py --offline -- python tools/stream_host_test.py
python tools/toolchain.py --offline -- moon test pipeline --target wasm-gc --deny-warn
```

合成记录在第 8 格缺行、第 13 格时间偏移、第 21 格缺值。分块大小 1、5、32 均只保留起点 0 和 24，拒绝 5 个窗。另有 14 个非法输入任务必须失败。[命令行记录](docs/stream-host-results.json)与 [8 项库测试](pipeline/stream_wbtest.mbt)分别覆盖文件解析和流状态，包括零功率、截断后续传、取消、超长缺口及容量上限。

### 3. 从大文件读取传感器区间

```sh
python tools/toolchain.py --offline -- python tools/large_wave_check.py
```

要求本地文件系统支持稀疏文件。分别在 RF64、BW64 双声道 PCM16 **合成稀疏文件**上跨越 4 GiB 检查 512 帧，逐位核对 32 帧截取结果，并拒绝越界读取。场景 2 的 `push_wave` 测试另在三声道 RF64 小样上交换声道顺序、分块并跳过缺口，与批处理复谱逐格比较。两项检查的输入规模和用途不同。

## 完整验证与其他入口

```sh
python -m pip install -r requirements-dev.txt -r requirements-browser.txt
python -m playwright install chromium
python tools/toolchain.py --offline -- python tools/verify.py --browser --large-wave --report _build/acceptance/summary.json --receipts _build/acceptance
```

[复验与交付说明](docs/RELEASE.md)说明如何核对源码、安装归档及公开注册表版本。`web/stream.html` 用于浮标回放，`web/lab.html` 用于 NOAA 384 小时潮位及本地 WAV，`web/viewer.html` 用于单列观测。三页由上述命令生成，下载发行包也可直接打开。

| 开发任务 | 调用入口 |
|---|---|
| 计算单边功率密度、频带积分和复互谱 | [DPSS 与多窗估计](pkg.generated.mbti)及[数值设计](docs/DESIGN.md) |
| 比较多通道相关性和条件相干，辨认窄带谱线 | [谱矩阵](multichannel/README.md)、[Thomson 检验与不确定度](inference/README.md) |
| 读取仪器文件、对齐时钟或处理不规则采样 | [WAVE 区间读写](recording/README.md)、[时间戳拟合](irregular/pkg.generated.mbti)、[命令行](docs/OPERATIONS.md) |
| 跟踪谱峰、转换采样率 | [时频变换](timefreq/pkg.generated.mbti)、[多相重采样](resample/pkg.generated.mbti) |

## 一月新增与适用边界

十二月 [0.2.1](https://github.com/zhangbowen2006/SlepianKit/tree/6b987c8f0b8fc436f9cb90d45d675c586d29f41c) 的 7,725 行属于既有工作。它已有 DPSS、批量谱矩阵、时钟审计和 WAVE 区间读取。一月新增 [跨块状态与质量报告](pipeline/stream.mbt)、[文件入口](tools/stream.mjs)、[独立季度对照](tools/stream_oracle.py)、断网回放及可逐文件核验的发布流程。[比较本期代码](https://github.com/zhangbowen2006/SlepianKit/compare/6b987c8...v0.3.0) · [生态比较与参赛规则](docs/JANUARY-RULES.md)

适合共享标称时间格的 2–32 路信号。一个通道失效会拒绝整个同步窗，缺测集中在特定天气时可能产生选择偏差。实测按发布时刻对齐，各传感器的平均周期可能不同。缓冲上限约束库保留的采样帧，宿主输入、临时变换数组与运行时内存另计。尚未验证硬实时、Native 运行或其他浏览器。谱峰和相干度不能证明因果关系。

源码采用 [MIT](LICENSE)。[实现依据和 AI 辅助说明](docs/ORIGIN.md)与[第三方声明](THIRD_PARTY.md)分别列出算法、观测来源和再分发条款。
