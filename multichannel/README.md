# 多传感器互谱、传递函数与运行模态

一次测量有多个同步传感器时，只看每个通道的功率谱无法判断它们的共同变化来自哪里。此包从相同的时间帧和锥窗求整个复数谱矩阵，可以在同一套频率和标定单位下检查输入输出传递关系、控制另一路信号后还剩多少线性相关，以及哪些通道在谱峰附近有相似的运动模式。

## 用法

在 `moon.pkg` 中导入根包和 `zhangbowen2006/slepiankit/multichannel`（下例别名分别为 `@mt`、`@mc`）。调用均返回数值或抛出结构化异常。

```moonbit
let windows = @mt.dpss(256, 3.5, 6)
let s = @mc.estimate([accelerometer_x, accelerometer_y, reference], 512.0, windows, 512)
let bin = s.at(24)  // Fs/NFFT = 1 Hz
let direct = bin.pair(0, 1)
let conditioned = bin.partial(0, 1, [2])
let model = bin.regress(1, [0, 2], ridge=0.01)
let band = s.band(20.0, 30.0)
let dominant = band.modes(1)
```

`direct.coherence` 和 `conditioned.coherence` 可以直接对照。如果两传感器的共同输入已被参考通道很好地解释，后者会下降。相关与相位不能单独证明因果关系。

## 单位、内存和异常

- 单个频点存储单边谱密度，积分后为相应传感器物理单位的乘积。互谱定义为 conj(Xᵢ)Xⱼ。正延迟的第二路呈负交叉相位斜率。每个通道按二进制指数缩放，完成外积后恢复物理单位。超出可表示范围会报错。
- 实数 FFT 支持奇偶长度。奇数长度没有 Nyquist 点，最末正频率仍应翻倍。band 积分按格点中心、左闭右开，在右端等于 Nyquist 时包括该端点。
- 最多 32 通道、FFT 长度 65,536、上三角总计最多 2,097,152 个复数格点。帧组同时使用只读锥窗。单位能量常规窗也可作为单窗输入，单窗互谱仅有一个样本外积，自然秩为一。此时正的普通相干度可恒为一，不适宜据此评价传感器关联的统计可靠性。
- `segmented` 处理等长度的同步记录，通过共同有效性掩码跳过跨越缺测的整帧；`MatrixAverage` 供长记录逐帧调用，可设置正权重，快照不与累加器共用可变存储。不假设重叠帧独立。

## 可组合的分析步骤

| 分析 | 接口 | 解释 |
|---|---|---|
| 标定与选通道 | `Hermitian.calibrate`、`select` | 复数响应可同时修正灵敏度、极性和相位。矩阵按 conj(gᵢ)Sᵢⱼgⱼ 变换。 |
| 双路估计 | `pair` | H1=Sxy/Sxx，H2=Syy/conj(Sxy)。分母为零时相应结果为 None。 |
| 多参考拟合 | `regress` | 用所有选定参考预测响应谱。系数按原物理单位返回，同时报告原信号下可解释的功率分数与残余功率。 |
| 偏相干 | `partial` | 通过 Schur 补消去参考。可选加载是参考相关矩阵对角线上的独立噪声，须披露数值。无剩余信号的相干度返回 None。 |
| 模态分解 | `modes`、`modal_assurance`、`track_shape` | 复 Hermitian Jacobi 迭代求非负模态功率和相位归一化的通道振型。MAC（模态保证准则）对整体复数倍不变，模板匹配可筛选谱峰附近的相似振型。重复特征值的单个向量不能唯一辨识。 |
| 估计时延 | `delay` | 在最长的连续高相干频段展开相位并按相干度加权拟合斜率，输出参与格点和弧度残差。相邻合格格点之间若出现超过 π 的真实相位变化可能产生歧义。 |
| 阵列合成 | `steering`、`beam_power`、`minimum_variance` | 给定每通道到达时间或复响应，可以相位对齐后求功率，或求有失真约束的最小方差权重。分别报告加载模型及观测数据中的功率。 |

控制通道先按标准差归一化，随后在相关矩阵上做 Cholesky 分解。`ridge=0` 时线性相关的参考会触发 Singular。加入对角加载可能使模型可解，但会改变问题。`pivot_ratio` 为最小和最大 Cholesky 平方主元之比，用于识别弱主元，不等于矩阵的精确条件数。

## 独立复验

```sh
moon test multichannel --target wasm --deny-warn
python tools/multichannel_oracle.py
```

Python 脚本生成四组可复现的四通道相关信号，将完全相同的输入交给独立编译的 MoonBit Wasm 和 SciPy。SciPy 逐窗计算 `csd`；NumPy 独立使用 `solve`、`eigh` 和矩阵乘法复核归一化、回归、偏相干、模态、波束与校准。不在 MoonBit 运行时调用 Python。详见 [逐项误差](../docs/multichannel-results.json) 以及 [SciPy CSD 文档](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.csd.html)。该实验使用同步合成信号，未进行物理阵列的时钟标定或现场故障诊断。
