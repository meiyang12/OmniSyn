# Analysis notes / 方法说明

_Optional controls, evidence interpretation and calibration · OmniSyn 1.0.9_

---

## ⚙️ Learnable tandem thresholds / 可学习的串联折叠阈值（实验功能）

Desktop → Advanced → Tandem JSON. Choosing a profile enables adaptive interspecies collapse. The independent competition checkbox stays optional. No profile is enabled by default. The JSON is read as numbers only; any embedded command is ignored.

桌面端高级参数选择 Tandem JSON 即启用自适应折叠。双侧竞争另选；不加载则保持旧版默认。训练示例：

    omnisyn learn-tandem --training train.tsv --model profile.json

The training TSV has family, distance, overlap, prominence, label. If split is present, all rows must be train. Use a single score channel, neighbouring genes on the same chromosome and non-empty partner profiles. distance = absolute rank difference, overlap = partner Jaccard, prominence = 0 for same winning partner, otherwise smaller of the two best/second score ratios (singleton ratio 1e30). label 1 means merge supported; 0 means keep separate. Omit unknowns. Keep entire homolog clusters and evaluation species outside training. The tool cannot establish independence for you. Never infer biological truth from the model's in-sample metric.

Grid: distances 2/1/3, Jaccard 2/3, 0.25, 0.5, 0.8, 1; peak ratio 1.1, 1, 1.03, 1.2, 1.5. Equal class weights, equal families within class. First maximizer wins. Copy the printed flags into chain/run/multi. The distance also affects local competition when enabled. Competition strength remains manually configurable with --competition-ratio (default 1.1). There is no automatic refit during inference.

CLI 参数直接记录在项目中。学习目标是邻近基因是否应折叠，不是共线区块发现、正交概率或拷贝功能分类。

## 🔧 Experimental algorithms / 实验功能

Defaults remain fixed. For interspecies chain, run or multi:
`--adaptive-tandem --tandem-competition --auto-permutations --permutations 10000`.
Studio: advanced options; competition includes adaptive collapse. Do not use adaptive collapse for self mode.
旧版固定策略仍是默认。桌面端高级参数可分开启用自适应和自动置换；双侧竞争已含自适应。仅跨物种。自动置换时 permutations 是上限，默认 200 次不会提前停止。

- Within the rank gap, adjacent co-hits must share at least 2/3 of their partner union. Distinct within-channel peaks (>1.10× runner-up or sole hit) veto a merge. Stronger overlap first, complete-link check across components. See tandem_decisions.tsv. This is not a tandem duplication classifier.
- Optional competition removes a compacted pair only if **both** local alternatives exceed its score by >10% within the same channel. Inspect tandem_competition.tsv. This can suppress true paralogs. No global one-to-one constraint.
- chain_summary.json → permutation_history: cumulative pooled null counts, checkpoints 500, 1000, 2000, …, cap. Stop on unchanged pass vector and zero borderline calls. Diagnostic band ±(3.29 SE + 4/B) divided by number of observed blocks at or above the score, monotonized like the point estimate. Not a sequential FDR guarantee. At cap inspect borderline even if pass vector looks stable. Use fixed budgets for confirmatory comparisons.
- `omnisyn calibrate --evidence anchor_evidence.tsv --labels labels.tsv --outdir NEW` uses external TSV gene_a, gene_b, label (0/1), family, split (train/test). Disjoint genes per side and disjoint families required. Unknown pairs are not negatives. Per-grade Laplace estimates, family bootstrap intervals if possible, held-out Brier and constant baseline on the same covered subset. Test-only grades left blank. Use independent labels for your endpoint. No pretrained orthology probabilities.
- 等级只是匹配支持，不能当正交概率。校准需要独立参考表，按家族分训练集和测试集；不要用参与打分的反向搜索或结构域同时作真值。查看 scores.json 的 tested、unscored 和 baseline，Brier 越低越好。

## 🔎 Homology evidence / 同源证据

### Evidence / 查看同源证据

项目页 → Evidence / 同源证据 → 选择等级或搜索基因 ID。双物种 seq / hybrid 可勾选「反向序列验证」，会重新做 B→A 搜索，需要序列比对软件。仅有 3Di 表不能自动提供反向序列证据。多物种每个已计算的比较独立出表。保留旧项目的原始结果，需重新分析才能产生新字段。

- run: outputs 03_chain/anchor_evidence.tsv and evidence_summary.json. chain: same files directly in the output folder. multi: each pair's chain folder.
- Use --verify-reverse with run (paired seq/hybrid); alternatively --reverse-hits B_to_A.m8 with run or chain. Use the same sequence aligner, database version and cutoffs in both directions. Ranks use descending bit scores after the E-value threshold, within supplied lists, not all proteins. A tied first place is not a unique best match. Unscored two-column lists do not count as scored support.
- Optional --diagnostics checks.tsv columns (tab-separated): query, target, method, rank, evalue, alignment_length, query_pfam. Provide both directions, one row per ordered pair per method. Use NA for unreported matches, semicolons for domains. Domain evidence is supplied, not inferred by the app. Use the same ID namespace. A missing report is not a negative result.
- Conflicting: both partners have a better sequence alternative in the same method. This flag takes precedence. High: qualifying structure hit plus a unique reciprocal best sequence hit or independent bidirectional first ranks with a shared domain. Supported: qualifying sequence hit or external bidirectional sequence support. Candidate: remaining anchors. The external check requires both E-values within the configured sequence cutoff and alignments at least 50 residues long. This is a screening convention, not a learned threshold.
- structure_state: hit / excluded_by_selection / no_qualifying_hit / unknown_scope / not_run. No inference about search coverage is made from a missing row in a cached table.
- “High”不是直系同源鉴定；“Conflicting”不是证明无同源关系；“Supported”可能只有单向序列匹配。选择性 3Di 会排除已有序列命中的蛋白，因而没有 High 并不代表分析失败。可用 --selective-3di off 对完整输入搜索；计算成本更高。区块经验 FDR 不是单个配对的错误率。
- Estimated time uses the median of up to five prior local completions matching parameters and direct input file size/mtime. No countdown is given for a first run or an overrun. The GUI includes stage messages and Chinese troubleshooting hints while retaining raw external logs.

### Native structural search

Install Foldseek with a locally compatible ProstT5 model and select its model directory. GPU selection concerns the model-driven createdb step, not necessarily search or conversion. Use fresh work folders. Keep the createdb, search and convertalis logs and check the backend in use; a GPU request alone is not proof of acceleration. The Windows bundle does not include Foldseek, its weights or CUDA. Portable users may supply precomputed .m8 files.
