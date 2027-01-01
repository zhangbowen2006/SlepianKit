# 复验 SlepianKit 0.3.0

[发布页](https://github.com/zhangbowen2006/SlepianKit/releases/tag/v0.3.0)提供单文件 HTML、完整源码和离线页面 ZIP、MoonBit 模块 ZIP、命令报告和校验值。下载 `SlepianKit-0.3.0-stream.html` 后直接用 Chromium 打开。`SlepianKit-0.3.0.zip` 内含 `web/`、`evidence/` 与 `history.bundle`。GitHub 自动生成的 Source code 仅含受版本控制的文件。

## 从源码复验

要求 Git、Python 3.13、Node.js 24、Windows 或 Linux x86-64 和支持稀疏文件的本地磁盘。使用 Git 仓库时先检出 `v0.3.0`。完整交付包也可用 `git clone -b main history.bundle ../SlepianKit-history` 恢复生成时的提交和父历史。离线页面本身不依赖开发环境。

```sh
python tools/toolchain.py
python -m pip install -r requirements-dev.txt -r requirements-browser.txt
python -m playwright install chromium
python tools/toolchain.py --offline -- python tools/verify.py --browser --large-wave --report _build/acceptance/summary.json --receipts _build/acceptance
```

用 `summary.json` 查看每条命令的退出码、耗时和测试数。`--receipts` 同时保留每个独立程序的 JSON 和 `consumer.zip`。有 Git 历史时，以下命令核对模块内每个路径与当前提交的原始字节。仅排除 Git 配置、CI、`.moonignore` 及两份十二月本地回执，完整清单写入报告。出现额外文件、漏项、重复成员或内容变化都会失败。

```sh
python tools/verify_package.py _build/acceptance/consumer.zip --report _build/acceptance/package-content.json
python tools/toolchain.py --offline -- python tools/consumer.py --registry zhangbowen2006/slepiankit@0.3.0 --archive _build/acceptance/consumer.zip --save-archive _build/acceptance/registry.zip --report _build/acceptance/registry.json
```

第二条需要联网，使用空白注册表缓存和独立工程。检查 `source_kind=registry`、`workspace_member=false`、`same_files=true`、三个后端各 14 个公开 API 测试。`same_zip_bytes` 另外检查整个压缩包的 SHA-256。文件内容相同也可能因打包元数据不同而得到不同的压缩包摘要，需按两项分别核对。[锁定版本与安装原理](TOOLCHAIN.md)说明每一步的环境。

## 重做完整离线交付

在干净 Git 仓库上选择不存在或为空的输出目录。

```sh
python tools/toolchain.py --offline -- python tools/release_local.py --browser --large-wave --output _build/releases/review
```

脚本从 `git archive HEAD` 解出新目录，重跑完整验证，按提交逐文件核验模块，随后从保存的 ZIP 再安装一次。`release.json` 记录 `revision`、`package_content`、`tests`、`separately_reinstalled` 和文件摘要。解包后没有 `.git`，因此 `tests.checkout` 为空，源提交写入 `tests.archive_revision`。在 GitHub 上运行的验收保留相应 `checkout.sha`。完整演示包包含机器实测耗时，重复构建该包的 SHA-256 可以变化。

## 证据边界

[十二月交付记录](https://github.com/zhangbowen2006/SlepianKit/blob/6b987c8/docs/RELEASE.md)及 `docs/local-run.json`、`docs/consumer-results.json` 等旧快照保留作历史比较。判断 0.3.0 请以本次发布附带的 `release.json`、`registry.json` 和对应 SHA 的 CI 回执为准。正式申报与验收由参赛者根据[当期条件](JANUARY-RULES.md)自行办理。
