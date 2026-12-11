# SlepianKit 本地验收记录

**2026-12-11 · 0.1.0**　数值库、Wasm 离线部署和公开数据回放均已本机验证。当前可用于技术演示与评审复核。公开开发记录、正式包发布和参赛者本人材料仍需完成，不能认定为已经通过赛事验收。

## 已执行的检查

| 评审问题 | 复验入口 | 本次结果 |
|---|---|---|
| 项目能检查、构建并运行吗？ | `python tools/verify.py` 与 `docs/local-run.json` | 全目标严格静态检查通过；Wasm、Wasm GC、JS 均 release 构建成功，每个后端 19/19 项 MoonBit 测试通过；格式检查、公开接口生成及两个示例运行通过。 |
| 数值结果来自独立参照吗？ | `python tools/oracle.py` | 13 组。与 SciPy 的对称 L2 窗、浓集率及逐窗 periodogram 对照，自适应合并另有 NumPy 参考。38,366 个 PSD 点最大绝对差 1.43×10⁻¹² 以内；60,128 个窗系数按整窗符号对齐后最大绝对差 1.84×10⁻¹² 以内。完整容差与样本组成在 JSON 中。 |
| 两台传感器的相位约定是否颠倒？ | `python tools/cross_oracle.py`、`moon run cmd/paired` | 与 SciPy CSD 独立比对 9 组、6,315 个频点，其中 129 个零功率点的相干度无定义；相干度最大绝对差 3.59×10⁻¹¹ 以内。两通道振动例为合成数据。 |
| 工具能吃进外部数据吗？ | `python tools/noaa_demo.py` | NOAA 旧金山站 384 条逐小时实测水位，核对每个时间戳及全部 1025 个输出频点，Wasm 与 SciPy 的密度最大绝对差 2.25×10⁻¹⁴ 以内，单位为 m²/(周期/日)。两频带的峰对应约 23.27 和 12.56 小时。 |
| 浏览器真的使用 Wasm 吗？ | `node tools/host_test.mjs`、`node --test tools/engine_test.mjs`、可选 `python tools/viewer_smoke.py` | Wasm 成品 44,900 字节、无宿主导入。Chrome 通过 file:// 打开 108,303 字节的内嵌 HTML，测试期间 0 个外部请求，验证了 CSV 拒错、1025 点导出、单位换算、键盘读数和窄屏。 |
| 独立应用能否消费实际发行归档？ | `python tools/consumer.py` | 新建独立模块，从 `moon package` 产物解包，在独立工作区解析公开 API。Wasm、Wasm GC、JS 三个后端各 5/5。该步骤没有使用注册表或上传包。 |
| 选择多窗估计有什么代价？ | `node tools/estimator_tradeoff.mjs` | 固定随机种子、320 条独立高斯噪声，指定频点上估计的标准差/理论 PSD 为 Hann 0.938、DPSS 0.461、Welch 0.401。给定配置下容纳单频信号 90% 能量的半宽为 1.0、2.5、3.75 Hz。降低方差伴随谱线变宽。 |
| 重用窗组有什么作用？ | `node tools/bench.mjs` | 本机 Node 24、i7-14650HX，N=1024、K=5：5 次中位数，配置约 2.18 ms，复用后每帧约 0.32 ms，含 JS 数据交换。不能外推到其他机器或硬实时场景。 |

环境为 Windows x64、moonc 0.10.17、moon 0.1.20261021、Node 24.22.3、Python 3.13.7、NumPy 2.5.4、SciPy 1.18.1。二进制摘要为 `0bea00c9ddd53a6376f0d1be1048548d91df2a4860475365ef340599c97ad767`。默认验证脚本不安装软件。可选的界面测试另需 Playwright 及 Chromium 系浏览器。各类独立检查在 `docs/*-results.json` 中分别记录。

## 这份记录不覆盖什么

- Windows Native 实际编译运行未通过环境准备。工具链报告缺少带 C++ 工具与 Windows SDK 的 MSVC 或 clang-cl 驱动。只对运行过的三个后端作动态验证结论。
- 没有真实风机或振动传感器硬件在环测试。浏览器检查覆盖 Chromium，未验证 Safari、Firefox 或目标用户设备的内存峰值。
- 频谱只揭示本段观测的频率结构。潮位演示不能辨识临近的每一个天文分潮，合成振动数据也不能作为故障诊断的准确率。
- 本地默认分支为 main，履历为本次 AI 辅助开发的实际提交，不能冒充参赛者此前持续公开维护。未创建公开 GitHub 仓库、未运行远程 CI、未登录或发布到 Mooncakes，未代填报名或个人信息。模块名 `local/slepiankit` 是明确的本地命名空间。
- 项目按实现、外部对照及用途划定边界，未为代码行数扩充无关功能。现有证据不能保证参赛资格、通过率或奖项。

## 正式提交前的顺序

1. 参赛者自行重跑示例与独立对照，确认理解带宽选择、频谱单位、合成与实测的区别；如实区分自己和 AI 的工作。建议带一段自己有权使用的数据进行验证并留记录。
2. 在本人有权使用的 GitHub 仓库公开现有真实历史，核对远程默认分支与 CI 结果，继续记录实际开发和问题修复。不要更改作者或拆空提交来凑数量。
3. 将模块及导入路径中的 `local/slepiankit` 统一调整为实际拥有的 Mooncakes 命名空间，填入真实 repository URL，再跑 `python tools/verify.py`。上架后，从新建项目实际安装发布版本，补上仓库、CI 与包页面链接。
4. 按[本期报名表](https://bxup9uklfcb.feishu.cn/share/base/form/shrcnWUMlgpbwHaXgzV7HmNhNhg)本人独立完成一页 Markdown 申报书。规则和自撰问题见 `docs/CONTEST.md`，是否认定该项目有效由赛方决定。
