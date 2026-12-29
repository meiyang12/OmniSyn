# From input files to a synteny figure

_OmniSyn Studio 1.0.9 · Desktop guide for Windows x64_

---

## 📦 Start the application

Choose one distribution. Neither Windows package requires a separate Python, Conda or R installation.

| Package | How to start | Where to find the guide and tutorial |
| --- | --- | --- |
| `OmniSyn-Studio-1.0.9.exe` | Double-click. Allow extraction to finish. A desktop shortcut is optional. | Paste `%LOCALAPPDATA%\OmniSyn\Apps\1.0.9` into File Explorer |
| `OmniSyn-1.0.9-Windows.zip` | Extract the entire ZIP. Run `OmniSyn_Studio.exe`. | Inside `OmniSyn_Studio`; keep `_internal` alongside the executable |
| `OmniSyn-1.0.9-source.zip` | For developers and CLI users. No interpreter or DIAMOND binary. | Read `README.md` after extraction |

The Windows launchers are unsigned. Verify the digest from a trusted channel. Follow local policy and consult your administrator if blocked; do not disable endpoint protection. Choose a writable results folder outside the installation.

![Home with three analysis choices and Run example](images/en-home.png)

_Figure 1. Choose an analysis to import raw data. Open existing results is for completed projects._

1. Use the top-right language switch if necessary. Click **Run example**. Preview demo figures only changes the view.
2. Expect one block and 40 anchors from two synthetic protein sets and bundled DIAMOND. No Ks is expected for this example because it lacks coding DNA.
3. Open a figure, click Next, then Previous. All plots returns to the gallery. Open output folder shows the project. Look under `OmniSyn/Examples` in Documents.

## 📥 Import a pair or one genome

| Task | Files per species | Match these identifiers |
| --- | --- | --- |
| Work from a genome | GFF3 + genomic FASTA | DNA records and GFF3 sequence names; the same assembly and CDS coordinates |
| Work from proteins | GFF3 + protein FASTA | Protein records and annotation IDs |
| Estimate Ks with protein input | Also provide matched CDS FASTA on both sides | Coding DNA and protein isoforms |
| Within one genome | Choose the self comparison and fill A only | Do not repeat the input as B |

![GFF3, FASTA, optional CDS, and output controls](images/en-input.png)

_Figure 2. Each column describes one species. CDS is not a substitute for genomic DNA._

1. Choose Compare two species. Drop a set of files into each column or browse individually. Give each species a label and verify the FASTA type. Do not use a transcriptome as a genome.
2. Select an output parent. Each desktop run gets a timestamped folder. Click Check files and IDs. Investigate partial matches before proceeding: ID overlap does not establish assembly identity.
3. Start with sequence mode and Generate plots with analysis. Click Run analysis. Follow the task log. After cancellation, let the process stop; do not treat a partial folder as complete.

## 🔄 Four-species exercise

Find `examples/tutorial` in the application directory or extract the standalone tutorial ZIP. Each of A, B, C and D has 80 artificial genes. The second sequence of D is represented by two fragments. This is a software exercise, not a biological observation.

![Selecting the manifest and comparison scope](images/en-multi.png)

_Figure 3. Choose a file for the manifest, but a directory for reuse._

1. Select Multiple species, open `species.tsv`, choose Adjacent and leave the reuse field blank. Check inputs. Use sequence mode, two threads and 200 permutations. Click Run multiple species.
2. Expect 2, 2 and 3 blocks for AB, BC and CD respectively, each with 80 anchors. Click Compute missing pairs and select a new output location. Keep the original inputs, manifest, results and logs.
3. Expect 3 reused comparisons plus AC, AD and BD: 6 pairs in total. Starting with All pairs is also possible. The 480 pair records are **not** 480 independent genes.
4. Use Compare to switch between All species and any computed pair. The two stacked views still use adjacent tracks. Each pair offers a ribbon, local view and dotplot. Switching does not restart analysis.

Use tab-separated columns `species`, `gff`, `pep`, `cds`, or `species`, `gff`, `genome` for genomic input. Relative paths start at the manifest folder. Reuse requires a completed compatible project from 1.0.5–1.0.9 and successful verification. If order, inputs, parameters or registered results no longer match, review the original project. To change settings deliberately, clear the reuse field and start a fresh run.

## 📊 Choose sequences and export

![Figure controls, navigation and export for the built-in example](images/en-chart.png)

_Figure 4. Switch plots at the top, edit settings on the left and export below. This protein-only example does not provide Ks._

1. In the four-species project, choose A → D. Click Select sequences. Search for `A_chr2` on the left and click Only matches. On the right click Linked to other side. Expect `D_scaffold1` and `D_scaffold2`, two blocks and 40 anchors. Apply selection.
2. A single search term matches substrings. Separate multiple exact IDs with commas or spaces. Searching alone does not change checkmarks. Top N uses anchor counts. Links require both ends. Show all links also clears the quota and resets the minimum to 1.
3. Ribbons display blocks; dotplots show positions. A local view is a gene window, not the entire selection. Use Project to locate genes. If the previous focal gene no longer matches, a new center is chosen. Each pair retains its own selection while the project is open.
4. Redraw after editing. Export SVG or PDF for further editing, or PNG for preview. Export sequence key from the ribbon or dotplot editor to preserve indices, IDs, display directions and counts.

![Matching A chromosome two to two scaffolds in D](images/en-select.png)

_Figure 5. Row counts precede selection; the bottom line counts links between the current selections._

> Display indices are not chromosome IDs. Spans end at the last annotated gene. Link-based sorting can strengthen a diagonal. Ribbons may flip sequences for display; dotplots retain native orientation. A diagonal alone is not evidence of karyotype conservation.

## 🔍 Verify and troubleshoot

| Situation | Check |
| --- | --- |
| Reopening | Select the project folder containing `project.json` and, for multiple species, `multi_index.json`. Do not open only a plot subfolder. |
| No blocks | Review species order, representative transcripts, IDs and `chain_summary.json`. Zero permutations means untested blocks. |
| Missing Ks | Inspect statuses in `kaks_pairs.tsv` and report the valid denominator. Missing is not zero. Recompute legacy estimates from CDS. Approximate YN00 does not replace PAML. Mixture peaks are not event dates. |
| Missing model | Sequence mode needs no model. Optional structure mode requires an external Foldseek installation and a folder with `prostt5-f16.gguf` or a compatible precomputed table where supported. |
| Reproducibility | Retain input files, manifest, software and tool versions, settings, seed and permutation count. Inspect `synteny_blocks.tsv` and `synteny_anchors.tsv`. Evidence tiers are not orthology assignments. |
| Sharing or removal | Check logs and `Methods.txt` for local paths. Redact a copy before sharing. To uninstall, close the application and remove only its version folder and shortcut. Keep your results. |

For support, provide the operating system, version, steps, a sanitized log and a minimal example. Do not include restricted datasets, models or identifying information.
