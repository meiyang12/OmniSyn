# Downloads and verification · 下载与校验

[Windows launcher](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-Studio-1.0.9.exe) · [Portable build](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Windows.zip) · [All v1.0.9 assets](https://github.com/meiyang12/OmniSyn/releases/tag/v1.0.9) · [中文手册](manual-zh.md) · [English guide](manual-en.md)

## Windows x64

Use one Windows package, not both. The launcher extracts the application to `%LOCALAPPDATA%\OmniSyn\Apps\1.0.9`. The ZIP lets you choose a folder. Keep the full folder together. Download the [SHA256 list](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/SHA256SUMS.txt) and compare it with the file you actually saved. Example in PowerShell, from your download folder:

Windows 只需二选一。请在下载目录打开 PowerShell，根据实际文件名运行下面相应的一行，对比[校验清单](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/SHA256SUMS.txt)中的同名记录。

```powershell
Get-FileHash -Algorithm SHA256 -LiteralPath ".\OmniSyn-Studio-1.0.9.exe"
Get-FileHash -Algorithm SHA256 -LiteralPath ".\OmniSyn-1.0.9-Windows.zip"
```

| File | SHA-256 |
| --- | --- |
| Launcher EXE | `445d98f8d29b8bed59ed126616ab83290004334af6ace934fb46cd9adabe6af4` |
| Portable ZIP | `bb3b9a3550b5268aa1ac999303af78c5e90ff29d880c9d5715fda9be6e6b7138` |

Do not run a mismatched download. Checksums check file integrity; they do not sign the executable. Both builds are unsigned. Follow your organization's software policy. For an optional installation check, see [the Windows verification procedure](BUILD.md).

校验不符时不要运行。校验和用于确认文件一致性，不能代替数字签名。单位如限制未签名软件，请联系管理员。[独立电脑检查说明](BUILD.md)

## Sources · 源码

[Application source](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-source.zip) · [Third-party sources](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-third-party-sources.zip) · [Licenses and redistribution](../THIRD_PARTY.md)

The checksums refer to the named release assets, not GitHub's generated source snapshots. The repository adds bilingual landing pages and tutorial screenshots to the packaged source. No search, chaining or plotting code was changed for the repository.

校验清单用于同名发行附件，不适用于 GitHub 自动生成的源码快照。仓库另含中英文首页和教程截图，程序源码与发行版一致。
