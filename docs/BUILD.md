# Windows build and acceptance

_Release 1.0.9 · For maintainers / 构建与独立验收_

---

## 📋 Inputs

Use the unpacked source directory on Windows x64. Use CPython 3.13.9 x64 [^1] with its original `LICENSE.txt` beside the interpreter, Windows .NET Framework 4.x x64 C# compiler, and an isolated build directory named `work`. Do not build into an existing distribution. Keep only this Python and system tools on the build PATH.

1. Install the wheels from `windows-build.lock` using `python -m pip install --require-hashes --only-binary=:all: --report work/deps.json -r windows-build.lock`. Use a clean interpreter containing only pip. Preserve the installation report.
2. Extract the official Windows DIAMOND 2.2.9 [^2] into `bin/diamond.exe`. Keep the original archive at `work/upstream/diamond-windows.zip`.
3. Place the six unchanged source archives listed in `Notices/SOURCES.tsv` into `work/upstream`. Verify their checksums. For each Qt or PySide archive also download the sibling `.sha256` file from the same upstream URL with that suffix appended. Copy `docs/images` as `work/screens`.
4. Build from the source root. The output directories `work/layout` and `release` must not exist. The build is not intended to reproduce signed timestamps or identical executable bytes.

## ⚙️ Build commands

```powershell
python -m PyInstaller --distpath work/frozen --workpath work/build packaging/OmniSyn_Studio.spec
python packaging/public_release.py work release
```

Before sharing, verify the new files, signed status, notices, source correspondence and checksums. Preserve the two source ZIPs next to both Windows builds.

## ✅ Clean computer check / 独立电脑验收

On a fresh x64 Windows computer without Python, Conda or DIAMOND, copy the complete distribution, check its origin, and open `Verify-Windows.exe` next to the launcher and `SHA256SUMS.txt`. Keep the text receipt it names. This automated check extracts to a temporary directory and tests the example. It cannot certify the machine itself or test a visible shortcut.

在未装 Python、Conda 和 DIAMOND 的独立 Windows 电脑上，把单文件程序、`SHA256SUMS.txt` 和 `Verify-Windows.exe` 放在同一目录，普通用户双击后者，保存显示的验收记录。另行记录系统版本、是否首次启动、语言切换、中文路径导入、补齐 6 对、导图和重开项目。手工再核对桌面快捷方式与 ZIP 版。受策略限制时请交管理员审核，勿关闭保护。自动检查只验哈希和临时解包示例，不代替人工验收。

## 🔗 Sources

[^1]: Python Software Foundation. https://www.nuget.org/packages/python/3.13.9
[^2]: DIAMOND. https://github.com/bbuchfink/diamond/releases/tag/v2.2.9
