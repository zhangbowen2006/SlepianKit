# 固定 MoonBit 版本与独立安装复验

本版在 Windows x86-64 和 Linux x86-64 使用同一份[工具链清单](../tools/toolchain.lock.json)。编译器固定为 `moonc v1.0.0-rc3+59b6157b9`，构建工具和运行器为 `0.1.20261218`，提交 `6ec65ea`。使用 Python 3.13 驱动安装。

```sh
python tools/toolchain.py
python tools/toolchain.py --offline -- moon version --all
python tools/toolchain.py --offline -- python tools/verify.py --browser --large-wave --dry-run
```

首条命令从 MoonBit 官方站点取得对应版本的 SDK 和标准库，核对 SHA-256 后在临时目录内解包并编译标准库。安装完成后将整个目录移到 `_build/toolchain/rc3`。启动器只为本次子进程设置工具链根目录和可执行文件搜索路径。需要保留安装时，可用 `--root` 指定一个位于清理范围以外的新路径，后续调用沿用相同参数。

SDK 的压缩包摘要已分别对照官方发布的 [Windows 校验文件](https://cli.moonbitlang.com/binaries/1.0.0-rc3%2B59b6157b9/moonbit-windows-x86_64.zip.sha256)和 [Linux 校验文件](https://cli.moonbitlang.com/binaries/1.0.0-rc3%2B59b6157b9/moonbit-linux-x86_64.tar.gz.sha256)。标准库摘要由项目对同版本官方 ZIP 和 tar.gz 原始下载分别计算并固定。可查阅[官方校验说明](https://www.moonbitlang.com/download#verifying-binaries)。

## 验证本地提交

准备 Node.js 24、数值参考环境、Chromium 和支持稀疏文件的磁盘。下列命令在项目根目录执行。

```sh
python -m pip install -r requirements-dev.txt -r requirements-browser.txt
python -m playwright install chromium
python tools/toolchain.py --offline -- python tools/verify.py --browser --large-wave --report _build/acceptance/summary.json --receipts _build/acceptance
```

验收脚本检查编译器版本、格式、所有目标的类型与警告，以及 `moon info` 生成的接口是否有差异。随后对 Wasm、Wasm GC 和 JavaScript 各自执行 Debug 和 Release 构建与测试，运行独立数值与文件参考、三个离线页面和两个大文件案例。摘要含命令退出码、执行时间、测试数、构建产物摘要及运行时的 Git 状态。GitHub Actions 会核对检出的提交是否与本次事件 SHA 相同。

## 在干净工程验证模块 ZIP

```sh
python tools/toolchain.py --offline -- python tools/consumer.py --save-archive _build/review/package.zip --report _build/review/local.json
python tools/toolchain.py --offline -- python tools/consumer.py --archive _build/review/package.zip --report _build/review/reinstall.json
```

本地流程新建工作区，消费实际 ZIP 解出的模块。两个报告的 `archive_sha256` 必须一致。复验正式发行包时，可直接把第二条中的路径换为交付的单独模块 ZIP。

## 公开版本发布后复验

下列步骤需要联网。启动器的 `--offline` 只禁止重新下载 SDK，`moon add` 仍会向 Mooncakes 请求指定版本。

```sh
python tools/toolchain.py --offline -- python tools/consumer.py --registry zhangbowen2006/slepiankit@0.3.0 --archive _build/review/package.zip --save-archive _build/review/downloaded.zip --report _build/review/registry.json
```

程序用新的空白 `MOON_HOME` 和独立应用目录执行 `moon add`，再用 `moon tree --json` 要求直接依赖的来源为 `registry`、版本精确相同且未加入工作区。它逐个比对下载 ZIP、实际安装目录和候选包内的文件，随后以冻结依赖模式运行三个后端的公开接口测试。找不到版本、文件内容不同或外部调用失败时，命令会返回非零退出码。

报告中的 `same_zip_bytes` 检查两个压缩包的原始字节，`same_files` 则比较文件路径及内容。若前者为假而后者为真，应记录两个归档的独立 SHA-256，检查 ZIP 打包方式或元数据差别。只有 `same_zip_bytes` 为真时，才能声称这两个 ZIP 的摘要完全一致。

在 GitHub Actions 里也可以选择同一个提交对应的分支或标签，手动运行 **Verify numerical library** 并勾选 `registry`。此模式先重跑常规验收，再把该次验收保留的 `consumer.zip` 与公开下载内容比对。结果和两个模块 ZIP 一起存放在对应 SHA 的验收制品中。
