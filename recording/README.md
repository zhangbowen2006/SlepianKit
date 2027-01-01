# Recording · 用录音文件驱动频谱分析

这个包读取手持记录仪、音频接口或振动采集器导出的未压缩 WAV。上层分析直接采用文件的采样率、声道顺序与样本时钟。跳过大文件的其他区段时，不需要先把它们转换为一串浮点数。

## 立即试用

以下命令在项目根目录运行。Node.js 只负责本地文件范围读取及输出，解析和数值运算均由编译后的 MoonBit 执行。

```sh
moon build --release --target js tools/recording_host
node tools/recording_cli.mjs your-recording.wav
node tools/recording_cli.mjs your-recording.wav 1024 256 0
node tools/recording_cli.mjs your-recording.wav 1024 256 0 new-excerpt.wav
node tools/recording_cli.mjs --spectrum your-recording.wav 0 65536 0 1024 512 3 5 2048
node tools/recording_cli.mjs --spectrum stereo.wav 0 65536 0 1024 512 3 5 2048 1
```

第二条显示格式、帧数及采集标记。第三条读取从样本帧 1024 开始的 256 帧并显示声道 0 的数值、RMS 等。第四条将该区间的所有声道原样切出；已存在的输出文件会被拒绝。最后两条分别按单路、双路分析指定范围。参数顺序为起始帧、总帧数、声道、窗长、步长、NW、窗数和 NFFT，可附第二声道。文件必须包含所选范围。

## MoonBit 接口

导入 `zhangbowen2006/slepiankit/recording` 与 `zhangbowen2006/slepiankit/recording/analysis`。核心 API 不依赖 Node.js 或文件系统。

```moonbit
let w = @recording.open_wave(bytes)
let n = w.frame_count()
let plan = @analysis.capture_plan(w, 1024, 512, 3.0, 5, 2048, Eigen)
let result = plan.analyze(w, 0, 0, n)
```

在可抛错函数或测试中调用。文件太大时，用 `open_source(文件长度, 范围读取回调)` 将存储交给宿主。回调接收无符号 64 位偏移及 32 位长度，必须返回恰好这么多字节。一次取窗可读相邻声道或重排声道；数字音频处理按帧计数，立体声单帧含两个标量。

| 功能 | 行为和单位 |
|---|---|
| 读取 | RIFF 和 RIFX 字节序、RF64 / BW64 的 ds64 大偏移、PCM 容器 8/16/24/32 位、IEEE 32/64 位，含 WAVE_FORMAT_EXTENSIBLE 的高位对齐、有效位宽和声道掩码。 |
| 测量 | 整数样本换算为归一化满量程单位，区间为 [−1, 1)；浮点保持原值。物理量转换需要用户的两点校准。满量程占用计数反映编码端点，不足以诊断削波原因。 |
| 分窗 | `Wave.windows` 显式指定保留或舍弃末尾短窗。`CapturePlan` 只积累完整窗，返回用窗数量与尾部遗留帧数。双路先累积两路自谱与复互谱，再求相干度。 |
| 时间轴 | 读取 BWF 参考样本、原始描述、UMID、v2 响度及编码历史，关联 cue 的标签、说明和区域，读取 smpl 循环。两个设备必须已同步，才可用 `align_broadcast` 对齐同一 ISO 日期、同采样率的采集。 |
| 导出 | `slice` 按原始字节截取。更新 BWF 首样本，非全段清除 UMID 与依赖全段的响度。保留区间内 cue、截短其区域长度、只保留完整的循环以及 INFO 字段。 |
| 新录音写出 | `begin_writer` 预知总帧数并生成正确头部，以有界块接收多声道数据，支持不可回寻的输出。整数溢幅默认拒绝，可显式设置饱和并获知受影响样本数。浮点不裁到 ±1。 |

## 边界和失败模式

- 只支持单个连续 data 块和未压缩定长样本。遇到 ADPCM、分段 wavl、未知子格式 GUID 或不完整帧会明确报错。不会推断物理校准、重采样或补写缺失时间。
- RF64 的目录和偏移是真正的 UInt64。公开帧索引最大 2,147,483,647；能越过 4 GiB 并不代表可分析无限长的文件。单次读最多 16M 个输出标量，文件模式按约 64 KiB 块跨声道解码。内存切片最多 128 MiB 音频；增量写入每批最多 16 MiB。
- 读取文件目录时跳过未知块，切片不复制含旧时间轴的私有块、iXML 或 ADM。对保留的 cue，切片按字节保留 labl、note 和 ltxt 的文本、用途、语言与代码页，只更新区域长度。同类注释重复时，`cues()` 显示最后一条，导出保留所有条目。展示文字时优先按 UTF-8 解码，失败时逐字节映射，不推断本地字符集。单个元数据块上限 8 MiB，关联注释列表总上限 32 MiB。
- BWF 片段可以恰好结束于午夜，但不能包含次日的样本。跨采样率同步、丢帧恢复不在本版范围。未知 bext 版本不允许重写。
- 录音级密度按完整分析窗等权平均，min/max 给出跨窗变化范围。重叠窗有关联，不能把窗数直接换算为独立观测的自由度。双路固定浓集率权重，任一自谱为零时相干度没有定义。
- 单文件、双路或重叠示例依赖采样同步这一前提，没有认证过任何具体品牌的记录仪。本项目没有对整个 BW64 的 ADM 元数据作完整实现。

## 复验

```sh
moon test recording --target wasm --deny-warn
python tools/recording_oracle.py
```

[差分结果](../docs/recording-results.json) 覆盖 11 个独立生成的音频案例。SciPy 和 Python 标准库负责产生或解码多数样本。带 ds64 表的案例额外对照原始 NumPy 数组，因为 SciPy 对这些表项的支持有限。另用 SciPy 逐窗 periodogram 与 CSD 验证立体声 WAV 到 129 个谱点的整条路径。两份专用 RIFF/RIFX 文件按字节核对了[区域标记与关联文本](https://www.recordingblogs.com/wiki/associated-data-list-chunk-of-a-wave-file)的导出，包含代码页 1252、重复注释及 9 帧截短至 5 帧的区域。

在支持稀疏文件的卷上还可以执行 `python tools/large_wave_check.py`。[大文件实测记录](../docs/large-wave-results.json)来自两个实际创建的 RF64、BW64 文件，各自逻辑长度 4,294,968,400 字节。在本机每个文件分配了 196,608 字节。测试经 Node 文件系统读取 512 帧跨越 4 GiB 边界的双声道数据，按位比对了从 4 GiB 之后截出的最后 32 帧，并检查越界请求被拒绝。脚本在项目构建目录先验证稀疏分配，Windows 上使用 [FSCTL_SET_SPARSE](https://learn.microsoft.com/en-us/windows/win32/api/winioctl/ni-winioctl-fsctl_set_sparse)，不支持时终止。数据由测试脚本生成，用来验证大偏移寻址，未测试连续读取数 GiB 实际采集样本的吞吐量。

格式依据包括 [McGill WAVE 文档](https://www.mmsp.ece.mcgill.ca/Documents/AudioFormats/WAVE/WAVE.html)、[EBU Tech 3306 RF64](https://tech.ebu.ch/docs/tech/tech3306v1_1.pdf)、[EBU Tech 3285 BWF](https://tech.ebu.ch/docs/tech/tech3285.pdf) 及 [ITU-R BS.2088 BW64](https://www.itu.int/rec/R-REC-BS.2088/en)。本实现按格式说明独立编写。测试信号由脚本生成，不分发第三方录音。

若本机 SciPy 安装包附带测试数据，脚本还会挑选其中 8 个实际发行的音频样本文件（含大端浮点、RF64 和可扩展格式），读取尾部多个声道与 SciPy 对照。本机额外覆盖 460 个标量，文件不复制到本项目。一次 RF64 比对发现，文件的普通 fact 计数为 4410，而 ds64 的备用位置为 41745；EBU Tech 3306 §3.4 明确以非哨兵的 32 位字段为准。因此读取器按文件头给出的优先级取数，而不会无条件强制两者相等。
