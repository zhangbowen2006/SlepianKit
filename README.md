# SlepianKit · 多窗功率谱估计

给 MoonBit 程序一段等间隔实数采样，返回每个频率的功率谱密度。可以读取单帧、连续重叠帧，或比较同步的两路信号。适合需要离线工作的浏览器、已有的 MoonBit 采集程序，以及希望把 Python 参考分析搬到 Wasm 的开发者。数值核心只依赖 MoonBit 标准库。当前为本地 0.1.0 版。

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

先将本库和应用放入同一个 MoonBit 工作区，在应用的模块依赖中声明 `local/slepiankit@0.1.0`，并在调用端的 `moon.pkg` 中导入 `"local/slepiankit" @mt`。运行 `python tools/consumer.py` 可看到一个独立模块对本库打包产物的消费验证。当前没有可供下载的 Mooncakes 正式版本。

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

单通道 DPSS 支持 2–8192 点，最多 32 个窗，FFT 长度须为不小于窗长的 2 的幂且最多 65536。信号必须为均匀采样的有限实数。库不推断采样率、不填充断点、不重采样。流式监测在一帧完整后执行计算，有工作缓冲区分配，没有硬实时保证。频率分辨能力受观测时长及窗带宽限制，增加零填充只能加密显示网格。本版不提供不规则时序分析、分潮拟合或自动设备诊断。

源代码采用 [MIT 许可证](LICENSE)。实测数据、数学依据及参考实现的出处见 [来源说明](docs/ORIGIN.md)。
