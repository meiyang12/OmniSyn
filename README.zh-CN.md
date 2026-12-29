# OmniSyn｜交互式共线性分析与比较基因组学

在 Windows 上导入注释和序列，查看不同物种的染色体对应关系，再定位到某个基因及其邻域。切换已计算的物种对或重新出图，无需重跑分析。批量计算也可以使用命令行。

[**下载 Windows 64 位单文件版 · v1.0.9**](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-Studio-1.0.9.exe)　·　[便携 ZIP](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Windows.zip)　·　[中文图文手册](docs/manual-zh.md)　·　[全部发行文件](https://github.com/meiyang12/OmniSyn/releases/tag/v1.0.9)　·　[English](README.md)

![OmniSyn 中文界面：从六个物种对中选中 A 和 D，红色标出 A021 基因](docs/images/zh-micro.png)

这是四物种模拟练习的实际结果。A 和 D 之间有 80 个锚点，当前局部窗口显示 27 个。红色基因是 `A021`。[跟着练习复现这张图](docs/tutorial.md)

## 第一次使用

Windows 序列分析已内置运行环境和 DIAMOND，不需要安装 Python、Conda 或 R。**不要点 GitHub 的 Code → Download ZIP 来下载桌面版**，那里提供的是源码。

| 需求 | 下载及操作 |
| --- | --- |
| 下载后直接打开 | [单文件版](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-Studio-1.0.9.exe)，双击并等待首次解包完成。 |
| 自己选择存放路径 | [便携版](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Windows.zip)，完整解压后运行 `OmniSyn_Studio.exe`，不要单独移动它。 |
| 练习多物种分析 | [模拟数据](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-tutorial.zip)，解压后选择 `examples/tutorial/species.tsv`。 |
| 离线查看手册 | 保存 [中文](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Guide-zh.html) 或 [English](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Guide-en.html) HTML 文件，在浏览器打开。 |

程序未签名，请[核验下载文件](docs/downloads.md)。如遇单位安全策略拦截，请联系管理员，不要关闭安全防护。

1. **先试运行。** 右上角切换语言，点击“一键分析示例”，预期得到 1 个区块、40 个锚点。“预览模拟图”不会运行分析。内置示例只有蛋白，没有 Ks 属正常情况。
2. **再导入数据。** 在首页选择单物种、双物种或多物种。每个物种提供 GFF3 和对应的基因组或蛋白 FASTA。走蛋白路线时，两侧还需提供匹配的 CDS 才能估算 Ks。
3. **检查文件与 ID。** 第一次建议用序列模式，开启同步出图，结果保存到软件目录之外。分析完成后用“查看物种对”及“上一张 / 下一张”切换。
4. **查找目标基因。** 在“项目”里定位基因，切到微共线性图。用“选择染色体 / 序列”筛选关联序列。导出 SVG 或 PDF 便于编辑，PNG 用于预览。保留完整项目目录，便于下次重开。

## 四物种练习能验证什么？

先做相邻比较，保留原项目并补齐两两比较，确认新项目复用 3 对、补算 3 对。全部物种总览只连接相邻轨道。要查看非相邻的 A 和 D，请切换到对应的物种对。

| 染色体筛选 | 全部序列的 Ks 点阵图 |
| :---: | :---: |
| [![A 第二条染色体关联 D 的两个片段](docs/images/zh-select.png)](docs/images/zh-select.png) | [![A 与 D 的全部配对点阵图](docs/images/zh-dotplot.png)](docs/images/zh-dotplot.png) |
| 筛选后有 2 个区块、40 个锚点。 | 完整结果有 80 个锚点，52 个有有效 Ks。 |

这是模拟数据，不能据此推断物种进化。缺失 Ks 不等于 0；区块显著不等于其中每对基因都是直系同源。可选的结构辅助搜索需要外部 Foldseek 和 ProstT5 模型，或兼容的预计算命中表。Windows 包不含这些模型或 CUDA。

[图文手册与排错](docs/manual-zh.md) · [练习步骤与命令行复现](docs/tutorial.md) · [方法说明](docs/METHODS.md) · [源码安装](README.md#command-line) · [版本说明](CHANGELOG.md)

## 引用和反馈

请注明[实际使用版本](CITATION.cff)、输入数据来源、比对工具、参数与随机种子。[反馈问题](https://github.com/meiyang12/OmniSyn/issues)时请提供系统、版本、复现步骤及去除真实路径的最小示例，不要上传未公开数据。

原创代码采用 [MIT 许可](LICENSE)。Windows 依赖按[第三方条款](THIRD_PARTY.md)分发。转发 Windows 程序时请同时提供 [OmniSyn 源码](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-source.zip)和[第三方源码](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-third-party-sources.zip)。
