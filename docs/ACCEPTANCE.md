# SlepianKit 0.3.0 验收清单

**核对对象**为 [v0.3.0](https://github.com/zhangbowen2006/SlepianKit/tree/v0.3.0) 和 `zhangbowen2006/slepiankit@0.3.0`。[发布页](https://github.com/zhangbowen2006/SlepianKit/releases/tag/v0.3.0)提供最终 SHA、原始回执、独立安装结果及 SHA256SUMS。运行方法见 [README](../README.md) 和[重建步骤](RELEASE.md)。

| 核对项 | 可判定的预期 | 证据 |
|---|---|---|
| 跨缺口的真实三路观测 | 13,031 行、73 个缺失格、17 个坏行，201 个候选窗中 154 个有效、47 个拒绝。四种分块的矩阵逐项相等 | [观测与许可](stream-observations.md) · [SciPy/NumPy 结果](stream-results.json) |
| 错误输入和中止 | 合成缺陷只留下起点 0、24。14 个非法任务全部拒绝。取消保留已完成统计，长度不符允许补传 | [入口报告](stream-host-results.json) · [库测试](../pipeline/stream_wbtest.mbt) |
| 分块文件采集 | RF64 选通道重排与批量矩阵相同。两个稀疏文件分别跨 4 GiB 读 512 帧，截取 32 帧逐位相同 | [分块测试](../pipeline/stream_wbtest.mbt) · [边界脚本](../tools/large_wave_check.py) |
| 数值基线 | 既有 DPSS、复互谱、矩阵、推断、文件、信号变换和 384 小时 NOAA 潮位对照通过 | [编排脚本](../tools/verify.py) · [历史基线](https://github.com/zhangbowen2006/SlepianKit/blob/6b987c8/docs/ACCEPTANCE.md) |
| 工具链与浏览器 | RC3 格式、全目标严格检查和接口一致。JS、Wasm、Wasm GC 的 Debug、Release 每组至少 68 项。三个离线页无外部请求或未处理异常 | [CI](../.github/workflows/verify.yml) · [离线交互](stream-browser-results.json) |
| 交付一致性 | Git、归档、注册表逐文件相同，空缓存精确安装后各后端 14 项通过 | [源码核对](../tools/verify_package.py) · [独立应用](../tools/consumer.py) |

一月新增的技术工作包括绝对时间格上的跨块判窗、缺口快速跳过、质量事件与有界缓存、矩阵累加、收尾和可取消回放。十二月已有的 DPSS、批处理、时钟审计及读写库共 [7,725 行](size-v0.2.1.json)，不作本期新增。[提交差异](https://github.com/zhangbowen2006/SlepianKit/compare/6b987c8...v0.3.0)可核对实际范围。

**限制**包括时钟必须可映射到公共采样格，失效通道会使整窗被拒，缺测可能带来选择偏差。只复验所列后端和 Chromium，稀疏文件测试不能证明持续采集吞吐。申报资格、既有记录、官方赛期、本人撰写和提交另按[赛事核对记录](JANUARY-RULES.md)处理。
