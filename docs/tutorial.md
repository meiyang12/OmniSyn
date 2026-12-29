# Four genomes, six comparisons · 四物种实操

[Get the example ZIP](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-tutorial.zip) · [Windows](https://github.com/meiyang12/OmniSyn/releases/tag/v1.0.9) · [English manual](manual-en.md) · [中文手册](manual-zh.md)

**Goal:** follow chromosome 2 in A to its two corresponding fragments in D. No real sample is used. A–D are artificial assemblies with 80 genes each. In D, the second chromosome is split deliberately. This exercise tests the workflow, not biological accuracy.

**目标：**用模拟数据追踪 A 的第二条染色体，找出它在 D 中对应的两个片段。A、B、C、D 各有 80 个模拟基因。D 的第二条染色体被人为拆成两段。

## 1. Start a multi-genome project · 新建项目

Extract the tutorial. Choose **Multiple species** and select [species.tsv](../examples/tutorial/species.tsv) inside `examples/tutorial`. Keep the GFF3, proteins and CDS beside that file. Use an empty output location outside the program folder. Choose **Adjacent**, leave reuse blank, then check IDs.

解压练习包，在“多物种比较”中打开 `examples/tutorial/species.tsv`。清单与其余 12 个文件保存在一起。输出位置选在程序目录外，保留“相邻物种比较”，复用目录留空，点击“检查文件与 ID”。

![Selecting the species manifest and adjacent comparisons](images/en-multi.png)

Use **sequence mode**, **2 threads**, **200 permutations**, **seed 42** and otherwise keep defaults. With the bundled DIAMOND, check the three adjacent comparisons below. Choose **Compute missing pairs** and a new destination. Keep the original inputs, order, parameters and project unchanged.

用序列模式、2 线程、200 次置换、随机种子 42，其余采用默认值。先核对相邻的三对，然后点“补齐两两比较”，另选输出目录。不要移动旧项目，也不要调整物种顺序、输入或参数。

| Pair | First run | Expanded run | Blocks | Anchors |
| --- | --- | --- | ---: | ---: |
| A → B | Computed | Reused | 2 | 80 |
| B → C | Computed | Reused | 2 | 80 |
| C → D | Computed | Reused | 3 | 80 |
| A → C | — | Computed | 2 | 80 |
| A → D | — | Computed | 3 | 80 |
| B → D | — | Computed | 3 | 80 |

## 2. Switch pairs · 切换物种对

**All species** shows stacked adjacent comparisons, not all six links. Choose **A → D** in **Compare**, then **Ks dotplot** in the plot menu. With all sequences shown, check for 80 anchors, including 52 with finite Ks. Grey points are missing estimates, not zeros. Of the 52, 28 exceed the displayed upper limit of 1.6.

“全物种总览”只连接相邻物种。在“查看物种对”选择 **A → D**，再选“Ks 点阵图”。完整范围内 80 个锚点，52 个有有效 Ks，其中 28 个超过色阶上限 1.6；另有 28 个无有效值。后两组数字碰巧相等，含义不同。

![A–D dot plot, directly exported from the tutorial project](images/plot-dotplot.png)

## 3. Follow chromosome 2 · 筛选关联序列

Open **Select sequences**. Search the left side for `A_chr2`, choose **Only matches**, then click **Linked to other side** on the right. Verify that only `D_scaffold1` and `D_scaffold2` remain checked on the right. The footer should report **2 blocks and 40 anchors**. Apply the selection.

点“选择染色体 / 序列”。左侧搜索 `A_chr2` 后点“仅选搜索结果”，右侧点“匹配对侧已选项”。确认勾选 D 的两个片段；底部统计应为 **2 个区块、40 个锚点**。点击“应用选择”。

![A_chr2 and both linked scaffolds](images/en-select.png)

## 4. Inspect a different region · 回到全图定位基因

**Show all links** restores the full range. This matters because `A021` is on chromosome 1, outside the selection you just made. Open **Project**, locate `A021` and inspect **Pairwise Micro-Synteny Locus**. The example window shows 27 local anchors. Export the result and keep the project folder, not just its images.

点击“恢复全部连接”。`A021` 位于第一条染色体，刚才只选了第二条，不恢复范围就无法复现下图。到“项目”定位 `A021` 并查看微共线性图。该窗口显示 27 个局部锚点。导出后保留完整项目，以便重开。

![A021 in a local synteny view](images/plot-micro.png)

**Display note / 显示说明**: Very short synthetic sequences can leave a wide margin in the v1.0.9 ribbon preview. Zoom in or use the local view and dot plot to inspect links. The margin is not a missing block. 模拟短序列的宏观图可能留白较大，可放大或切换微共线性图、点阵图核对。留白不代表区块丢失。

## Command-line equivalent · 命令行复现

After [installing the source](../README.md#command-line), make DIAMOND available on PATH. Run from the repository root using **new** output directories. The checks above used DIAMOND 2.2.9. Version and parameter changes can affect results.

安装源码并准备 DIAMOND 后，在仓库根目录执行，输出目录必须是新目录。以上结果使用 DIAMOND 2.2.9。修改版本或参数时结果可能不同。

```bash
omnisyn multi --manifest examples/tutorial/species.tsv --threads 2 --permutations 200 --seed 42 --plot --outdir tutorial-adj
omnisyn multi --manifest examples/tutorial/species.tsv --threads 2 --permutations 200 --seed 42 --plot --comparison all --reuse-from tutorial-adj --outdir tutorial-all
```

Open `tutorial-all` in Studio, not the plot directory. Its `project.json` should report `total: 6`, `reused: 3`, `computed: 3` under `comparisons`. This counts comparisons, not independent genes.

用 Studio 打开 `tutorial-all` 整个项目目录。查看 `project.json` 的 `comparisons`，应为全部 6 对、复用 3 对、新算 3 对。各物种对之间可能共享基因，不要把 480 条配对记录当作 480 个独立基因。
