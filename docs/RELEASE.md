# 本地评审与交付

从完整项目压缩包展开后，双击 `web/lab.html`。如果只想验证 MoonBit 包导入，保留发行目录中单独提供的模块 ZIP。二者的用途不同；只有模块 ZIP 能直接交给下面的 `--archive` 参数。

## 三项可独立核对的结果

| 输入和操作 | 可以看到的结果 | 复验入口 |
|---|---|---|
| 384 条 NOAA UTC 逐小时潮位，按给定规则拿掉 22 条，保留原来的时间戳 | 半日潮带的最强候选约为 1.9425 周期/日。换回完整观测及多窗算法，半日潮带的密度峰在 1.91015625 周期/日。两个峰对应不同输入和估计量。 | 实验台选择潮位并切换模式。[数据单位及来源](noaa.md) |
| 合成的 RF64、BW64 立体声文件，每个文件逻辑长度超过 4 GiB，已知尾部的样本值 | 能跨过 4 GiB 位置读双声道并按原字节导出最后 32 帧。超出结尾的取样被拒绝。文件系统会为中间无数据的区段保留空洞，实验不用写满 4 GiB。 | `python tools/large_wave_check.py`；另有[上游兼容样本与标记验证](recording-results.json)。 |
| 不规则时钟、主频正好落在频带端点、有静音段的录音 | 时间戳不被自动补齐；上界格点可被跟踪，静音帧的频率为 null。将 FFT 长度写成 7.9 或同时写两次 start 字段，会收到输入错误。 | [案例与输入契约](OPERATIONS.md)、[频率结果对照](signal-results.json)、[端到端记录](integration-results.json) |

## 从干净的源码重建

开发机需要 Git、MoonBit、Python、Node.js。数值对照依赖 `requirements-dev.txt`，两项离线界面测试另需 `requirements-browser.txt` 和已安装的 Chromium。大文件测试要求文件系统支持稀疏文件，不支持时会明确报错。只使用前三个数值后端不需要安装 MSVC。

```sh
python -m pip install -r requirements-dev.txt -r requirements-browser.txt
python -m playwright install chromium
python tools/verify.py --browser --large-wave --report _build/acceptance/summary.json --receipts _build/acceptance
```

对一个带历史、状态干净的本地仓库，还可以从当前提交重新生成可交付文件，目标目录应为空。若手头只有解压的文件，包内的 `history.bundle` 可用 `git clone -b main history.bundle ../SlepianKit-history` 恢复本次交付的仓库。

```sh
python tools/release_local.py --output _build/releases/review --browser --large-wave
```

该命令用 `git archive HEAD` 写出一个没有构建缓存和 Git 元数据的源码目录，在其中从头编译、测试、打开离线页面，随后打包。从已保存的模块 ZIP 再创建一个独立消费工程，在三个后端运行公开 API 测试。交付目录内有源码与演示 ZIP、MoonBit 模块 ZIP、单文件实验台和 `release.json`。JSON 包含所用提交、源码规模、命令执行结果和各文件的 SHA-256。完整项目包内的 `evidence/` 是此次从干净目录运行取得的原始报告。

单独复验交付的模块 ZIP（按实际路径替换下面的文件名）：

```sh
python tools/consumer.py --archive local-slepiankit-0.2.1.zip
```

## 正式参赛的边界

这次按 README 的可运行场景检查。选手确认尚无申报书，因此没有核对过一份已经提交的功能承诺。当前本地命名空间为 `local/slepiankit`，没有关联公开远端，也没有在注册表上架。真实归档的本地安装测试不能证明远端包可安装。

正式提交前，选手需要理解和说明技术路线与 AI 辅助范围，亲自撰写材料，并在自己有权使用的账号下公开真实历史、核对远端 CI、发布正确命名空间的包。公开进展与作者关系应据实陈述。本地复核按照[当期赛事信息](CONTEST.md)进行，最终以主办方审核为准。
