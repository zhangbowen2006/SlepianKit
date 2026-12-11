# 用旧金山潮位实测记录验证多窗谱

在 [NOAA 旧金山站 9414290](https://tidesandcurrents.noaa.gov/stationhome.html?id=9414290)，一天之内通常会出现多次水位起伏。这里取 16 天历史记录，看频谱中是否同时出现日潮和半日潮两个频带，并让独立实现在每个频率点复核结果。

## 数据从哪里来

[NOAA/NOS/CO-OPS 数据接口](https://api.tidesandcurrents.noaa.gov/api/prod/) 将 `hourly_height` 定义为已经质量核验的逐小时实测水位。[本次查询的原始 JSON](https://api.tidesandcurrents.noaa.gov/api/prod/datagetter?begin_date=20230101&end_date=20230116&station=9414290&product=hourly_height&datum=MLLW&time_zone=gmt&units=metric&format=json) 覆盖 UTC 2023 年 1 月 1 日 00 时到 1 月 16 日 23 时，采样间隔 3600 秒，水位单位为米，参照面为 MLLW（平均较低低潮面）。

[随库 CSV](../examples/noaa-9414290-hourly.csv) 保留 384 个时刻及原始水位数值，只将时间格式改为 ISO 8601 UTC，省略测量标准差及标志列。转换前检查本批记录的标志均为 `0,0`。没有填补、插值或删去水位低于零的观测。CSV 以 UTF-8、LF 换行规范化后的 SHA-256 为 `1c8cf972e2909731f430b6c716875522034de8b388ad11ce2574ce8c999b8cd4`。

数据署名 NOAA/NOS/CO-OPS。[CO-OPS 数据使用说明](https://tidesandcurrents.noaa.gov/disclaimers.html) 说明其政府服务器材料在未另作标注时处于公有领域，要求使用者注明来源。本仓库中的格式转换、频谱计算和解读由项目完成，未获 NOAA 背书。

## 复现与校验

使用已安装的 MoonBit、Node.js、Python、NumPy、SciPy，在项目根目录运行。默认会从[随附的 NOAA API 响应快照](../examples/noaa-9414290-hourly.json)重新提取数据，并逐条对照 CSV 中的站点观测、时刻、数值和原始质量标记。整个复核无需联网。

```sh
python tools/build_wasm.py
python tools/noaa_demo.py
```

若已将上面的 NOAA JSON 下载为本地文件，以下命令还会核对站点、质量标志和每一条原始观测，然后重新计算报告。

```sh
python tools/noaa_demo.py --source-json observations.json --report noaa-check.json
```

脚本逐行验证时间戳、数量、顺序与小时步进，发现缺测或重复会报错。先去均值，再以每天 24 个样本运行四个对称单位能量 DPSS（NW=2.5），按能量浓集率加权。Python 通过标准输入把数据交给 Node，Node 调用 MoonBit 编译的 Wasm。对照侧由 SciPy 单独产生窗和各窗周期图，再按相同的权重定义合并。

## 可以读出什么

| 预先指定的频带（周/日） | 实测谱峰（周/日） | 对应周期 | 峰值谱密度（m²/(周/日)） |
| --- | ---: | ---: | ---: |
| 日潮 0.70–1.30 | 1.03125 | 23.27 小时 | 0.53231 |
| 半日潮 1.65–2.25 | 1.91016 | 12.56 小时 | 0.47521 |

两套算法在两个频带内选中相同的峰值格点，全部 1,025 个谱密度值的最大绝对差约为 2.25×10⁻¹⁴ m²/(周/日)。完整数值见[复现记录](noaa-results.json)。

这里的谱峰是指定频带内的最大值。16 天记录的基本频率间距为 0.0625 周/日，所用窗的半带宽为 0.15625 周/日，全带宽为 0.3125 周/日。补零到 2048 点后，频率网格间隔缩小到 0.01171875 周/日，仅使曲线采样更密。这份记录和窗参数能展示两个宽频带，不能据此识别频率接近的单个天文分潮，也不能预测潮高或作为导航依据。
