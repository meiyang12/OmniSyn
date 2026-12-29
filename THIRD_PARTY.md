# Third-party software / 第三方软件

_OmniSyn Studio 1.0.9 · Distribution and replacement information / 分发及替换说明_

---

## 📋 Scope / 适用范围

The MIT terms in `LICENSE` cover original OmniSyn materials only. No upstream rights are transferred by that license. The Windows application uses the separate DIAMOND program under GPLv3 and replaceable Qt, PySide6 and Shiboken libraries under LGPLv3. The individual upstream notices and license texts control. No commercial Qt license is offered by this package.

MIT 仅适用于 OmniSyn 原创部分。Windows 包中的 DIAMOND 独立程序按 GPLv3 提供；Qt、PySide6 和 Shiboken 动态库采用 LGPLv3 开源选项。各组件分别适用原始条款；本包不授予商业 Qt 许可。源代码发行包不含第三方可执行程序。Foldseek、ProstT5 权重、CUDA、真实样本和研究数据未附带。

| Component | Distribution in Windows packages | Local notice location |
| --- | --- | --- |
| DIAMOND 2.2.9 [^1] | Unmodified separate process; GPLv3. Upstream component notices retained, including tantan. | `Notices/Upstream/diamond-2.2.9/LICENSE` |
| Qt 6.9.2 [^2] | Dynamic Core, Gui, Svg, Widgets and plugins; LGPLv3 option | `Notices/Upstream/qtbase-everywhere-src-6.9.2/LICENSES/` |
| PySide6 Essentials + Shiboken 6.9.2 [^3] | Dynamically loaded Python bindings, LGPLv3 option | `Notices/Upstream/pyside-setup-everywhere-src-6.9.2/LICENSES/` |
| CPython 3.13.9 [^4] | Python runtime and bundled third-party components | `Notices/Python/LICENSE.txt` |
| PyInstaller [^5] | Bootloader, applicable license exception | `Notices/Wheels/pyinstaller/` |
| Scientific and other packages | Original wheel notices and included libraries, including OpenBLAS | `Notices/Wheels/` and packaged license files in `_internal` |

The Qt and PySide6 license directories include `LGPL-3.0-only.txt` and `GPL-3.0-only.txt`. Copyright remains with the authors listed in the source archives and notices. The software is provided without warranty to the extent permitted by the respective licenses.

## 📦 Corresponding sources / 对应源码

For this release, distribute **both** `OmniSyn-1.0.9-source.zip` and `OmniSyn-1.0.9-third-party-sources.zip` beside the Windows EXE and ZIP, at the same download location, free of charge and without additional access restrictions. Keep access available while distributing these binaries. For offline copies, include these archives. The second archive contains unmodified upstream DIAMOND, qtbase, qtsvg, qtimageformats, qttranslations and pyside-setup source trees with build files. No local modifications to those components are claimed.

发布者请将上述两个源码包与 Windows 程序放在同一下载位置，提供同等、免费、无额外限制的获取方式；离线转交时一并提供。不要只转发单个 EXE。`Notices/SOURCES.tsv` 列出源归档文件名、上游网址和 SHA-256；`Notices/BUILD-INVENTORY.tsv` 是构建环境清单，含测试工具，不代表全部随包运行。`Notices/FILES.tsv` 是 Windows 包内运行文件的校验清单。长路径的附录按 `Notices/paths.tsv` 查原始文件名。

## 🔧 Modification and replacement / 修改与替换

Use a copy of the extracted portable ZIP. Close Studio. The DLLs, plugins and bindings in `_internal/PySide6` and `_internal/shiboken6` can be replaced with modified, interface-compatible x64 builds. Keep paths and CPython ABI compatible, then run `OmniSyn_Studio.exe` directly. DIAMOND can be rebuilt independently and substituted at `_internal/bin/diamond.exe`. The build instructions for the application are in `docs/BUILD.md`. There is no restriction here on modification or reverse engineering for debugging modifications to LGPL-covered libraries.

使用完整便携包的副本，退出程序，按上述路径替换兼容库后直接启动目录内程序。可修改 LGPL 库并为调试这类修改进行逆向工程。替换后原哈希不再匹配；保留原包以便恢复。上游各版本源码附有各自构建文件。Windows 系统组件和微软运行库不由 MIT 重新许可。

## 🔗 References / 原始资料

[^1]: DIAMOND 2.2.9, GPLv3. https://github.com/bbuchfink/diamond/blob/v2.2.9/LICENSE
[^2]: Qt, obligations of the GPL and LGPL. https://www.qt.io/development/open-source-lgpl-obligations
[^3]: Qt for Python licensing. https://doc.qt.io/qtforpython-6/licenses.html
[^4]: Python Software Foundation, Python 3.13 license. https://docs.python.org/3.13/license.html
[^5]: PyInstaller license and bootloader exception. https://pyinstaller.org/en/stable/license.html
