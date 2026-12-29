# OmniSyn

**Interactive synteny analysis for annotated genomes.** Compare chromosomes, switch between species pairs, and trace a conserved region down to a gene and its supporting matches. Use OmniSyn Studio on Windows or run the same analysis modules from the command line.

[**Download for Windows x64 · v1.0.9**](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-Studio-1.0.9.exe)　·　[Portable ZIP](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Windows.zip)　·　[中文首页](README.zh-CN.md)　·　[Illustrated guide](docs/manual-en.md)　·　[All release files](https://github.com/meiyang12/OmniSyn/releases/tag/v1.0.9)

![OmniSyn Studio: species A and D selected from six comparisons, with A021 highlighted in a local synteny view](docs/images/en-micro.png)

*From four genomes to one neighborhood.* The highlighted gene is `A021`. The local window shows 27 of the 80 retained A–D anchors. [Recreate this view with the synthetic tutorial](docs/tutorial.md).

## Start on Windows

No separate Python, Conda, R or DIAMOND installation is needed for the bundled sequence workflow. **Code → Download ZIP** on GitHub downloads source code, not Studio.

| I want to… | Download | First step |
| --- | --- | --- |
| Open Studio directly | [Windows launcher](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-Studio-1.0.9.exe) | Open it and allow the first extraction to finish. |
| Keep the program in a folder | [Windows portable ZIP](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Windows.zip) | Extract the **whole folder** and open `OmniSyn_Studio.exe`. |
| Try a multi-genome comparison | [Four-species tutorial](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-tutorial.zip) | Extract it and load `examples/tutorial/species.tsv`. |
| Read offline | [English guide](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Guide-en.html) · [中文手册](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-Guide-zh.html) | Save the HTML file and open it locally. |

The Windows builds are unsigned. [Verify your download](docs/downloads.md) and follow your institution’s software policy. Do not disable security protections.

1. Open **Run example**. This runs DIAMOND on two synthetic protein sets. Expect **1 block and 40 anchors**. This example has no coding DNA, so a dot plot without Ks is expected.
2. For your own data choose **Compare two species**, **Within one genome** or **Multiple species**. Supply a GFF3 and matching genome FASTA or proteins per species. With protein input, add matching CDS on both sides to compute Ks.
3. Choose **Check files and IDs**, start with sequence mode, then **Run analysis**. Save your results outside the installation directory.
4. In **Results**, switch pairs using **Compare**. Use the plot menu or **Next** to change views. Export SVG/PDF for editing or PNG for a preview. Reopen the project folder to review it without rerunning.

[Import and export walkthrough](docs/manual-en.md) · [Four-species exercise](docs/tutorial.md) · [中文图文手册](docs/manual-zh.md)

## Explore the results

| Question | What to try |
| --- | --- |
| How do four assemblies compare? | Run three adjacent comparisons, then compute the missing pairs. Reuse requires compatible inputs, parameters and completed results. |
| Why is a connection missing? | Check the selected pair and **Select sequences**. Compare the displayed counts with the complete anchor and block tables. |
| Which genes flank my target? | Locate a gene in **Project** and inspect its local neighborhood. Independent tracks can use different scales. |
| How strong is a match? | Inspect anchor origin, evidence grade and alternative matches. A block q-value is not an individual gene’s probability of orthology. |
| Can I check remote matches? | Optional Hybrid mode uses external Foldseek and ProstT5 resources, or compatible precomputed hits. Model weights and CUDA are not bundled. |

| Choose linked sequences | Inspect synonymous divergence |
| :---: | :---: |
| [![Sequence selection showing two scaffolds linked to chromosome two](docs/images/en-select.png)](docs/images/en-select.png) | [![A–D dot plot for 80 anchors, including 28 without a finite Ks](docs/images/en-dotplot.png)](docs/images/en-dotplot.png) |
| A_chr2 links to two D scaffolds. | The full comparison retains 80 anchors, 52 with finite Ks. |

The examples use synthetic data. See the [methods and interpretation notes](docs/METHODS.md) for structural search, tandem handling, optional diagnostics and evidence labels. An unavailable Ks is not zero; the approximate YN00 calculation does not reproduce PAML exactly.

## Command line

Use Python 3.10 or newer in a fresh environment and run these commands from the repository root. The small replay uses supplied matches and requires no external search program after installation.

```bash
python -m pip install .
python examples/replay.py demo-check
omnisyn --help
omnisyn multi --help
```

Expected: `PASS: 1 block, 20 anchors, joint_conditional_v2`. Use a new output folder for each replay. For sequence searches from source install a supported aligner such as DIAMOND separately. [Try the adjacent → all-pairs commands](docs/tutorial.md).

For desktop development, install `python -m pip install ".[gui,dev]"`, then run `omnisyn-studio` or `python -m pytest`. [Build details](docs/BUILD.md) · [Changelog](CHANGELOG.md)

## Cite, report and redistribute

- Cite the [version you ran](CITATION.cff), input assemblies and external tools. Record parameters, seed and permutation count. No paper citation is required to download the program.
- [Report an issue](https://github.com/meiyang12/OmniSyn/issues) with version, OS, steps and a minimal example. Remove private file paths, sequences and identifiers from logs.
- [MIT](LICENSE) covers original OmniSyn code. Windows builds include separately licensed components. See [third-party terms](THIRD_PARTY.md). When redistributing, supply both the [OmniSyn source](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-source.zip) and [third-party sources](https://github.com/meiyang12/OmniSyn/releases/download/v1.0.9/OmniSyn-1.0.9-third-party-sources.zip) with the Windows builds.
