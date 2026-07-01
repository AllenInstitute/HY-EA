# HY-EA

Custom analysis code for the manuscript:

> **Molecular, anatomical, and functional organization of neuronal types in the
> hypothalamus and extended amygdala**
>
> Dong-Wook Kim, Zizhen Yao, Tomomi Karigo, Cindy T. J. van Velthoven,
> Michael Kunst, Changkyu Lee, Ning Wang, Delissa McMillen, Mengyu Liu,
> Kathy Y. M. Cheung, Stefanos Stagkourakis, Aliya Abdelhak, Darren Bertagnolli,
> Tamara Casper, Trangthanh Cardenas, Rushil Chakrabarty, Lindsey Ching,
> Michael Clark, Scott Daniel, Rebecca Ferrer, Jessica Gloe, Jeff Goldy,
> Junitta Guzman, Windy Ho, Katelyn James, Madhav Kannan, Naomi Martin,
> Rachel McCue, Emma Meyerdierks, Josh Nagra, Beagan Nguy, Paul Olsen,
> Elliot Phillips, Jacob Quon, Dana Rocha, Augustin Ruiz, Michael Tieu,
> Amy Torkelson, Alex Tran, Anish Bhaswanth Chakka, Lauren Kruse,
> Jeanelle Ariza Torres, Nick Dee, Jack Waters, Lydia Ng, Kimberly A. Smith,
> Bosiljka Tasic, David J. Anderson\*, and Hongkui Zeng\*
>
> _Manuscript under review at Nature (2026)._ DOI to be added on publication.

**HY-EA** = the **hy**pothalamus and **e**xtended **a**mygdala. This study builds
an integrative transcriptomic and spatial taxonomy of HY-EA neuronal cell types
in the adult mouse brain, based on the AIT21 taxonomy (ABC atlas; Allen Brain
Cell Whole Mouse Brain atlas), combining a reference scRNA-seq taxonomy, a "Behavior + snRNA-seq"
dataset, 27 published external datasets, and whole-forebrain MERFISH datasets,
and annotates cell types by behavioral activation (IEG expression), sex bias,
and the distributed "HEAD" (Hypothalamic–Extended Amygdala Distributed) network.

This repository holds the **MATLAB**, **R**, and **Python** code used for the
data analysis and figure generation in the manuscript.

## Repository layout

```
.
├── LICENSE            # Allen Institute Software License (2-clause BSD + non-commercial clause)
├── CITATION.cff
├── .gitignore
├── Matlab/            # MATLAB analysis & figure scripts (section-based; run cell-by-cell)
├── R/                 # R analysis & figure scripts
│   └── Source_file/   #   helper/utility functions sourced by the R scripts
└── scVI_integration_and_label_transfer/
                       # scVI integration & label-transfer code (Code Ocean capsule mirror; R + Python)
```

## Data paths

Scripts read/write data through **placeholder paths written as `path/to/...`**
(e.g. `readtable('path/to/meta_NN_F.HY_EA_AIT21.csv')`). Edit these to point at
your local copies of the data before running. Input/intermediate data are not
stored in this repository — see *Data availability* and *Supporting files*.

## MATLAB scripts

Section-based scripts (run cell-by-cell with `Ctrl+Enter`); many sections reuse
variables created by earlier scripts, so order matters.

| Script | Figure(s) | What it does |
| --- | --- | --- |
| `Matlab/HY_EA_Rev_Fig_3_ED_Fig_14_step_1.m` | Fig. 3, ED Fig. 14 (step 1) | Loads the AIT21 taxonomy (ABC atlas) and metadata, builds indices/color palettes, ingests reference info and normalized data. **Run first.** |
| `Matlab/HY_EA_Rev_Fig_3_ED_Fig_14_step_2.m` | Fig. 3, ED Fig. 13–14 (step 2) | Activity-score computation and plots/exports; DE with IEG sets. Requires the step-1 workspace. |
| `Matlab/HY_EA_Rev_ED_Fig_8.m` | ED Fig. 8 | Cross-dataset cell-type prediction comparison. |
| `Matlab/HY_EA_Rev_ED_Fig_15.m` | ED Fig. 15 | Activity-score dot plots (supertype and cluster). |
| `Matlab/HY_EA_Rev_ED_Fig_16.m` | ED Fig. 16 | Non-neuronal cells: activity scores, DE, IEG expression, dot plots and heatmaps. |
| `Matlab/HY_EA_Rev_ED_Fig_17.m` | ED Fig. 17 | Mito/OXPHOS gene filtering, per-behavior cluster filtering, DE result analysis. |
| `Matlab/HY_EA_Rev_ED_Fig_19.m` | ED Fig. 19 | MERFISH DE (edgeR/MAST/Wilcoxon results), binomial enrichment, Fos panels, heatmaps. |

## R scripts

Run interactively; scripts share a workspace. `Fig_pre_DW.R` sets up the common
objects, packages and (placeholder) data paths that the other scripts reuse.
Helper functions live in `R/Source_file/` and are `source()`-d by the scripts.

**Behavior + snRNA-seq pipeline**

| Script | Step |
| --- | --- |
| `R/Fig_pre_DW.R` | Setup / preprocessing. **Run first.** |
| `R/Behavior_snRNAseq_step_1_pre_QC.R` | Step 1 — pre-QC preparation |
| `R/Behavior_snRNAseq_step_2_QC.R` | Step 2 — quality control / filtering |
| `R/Behavior_snRNAseq_step_3_DE.R` | Step 3 — differential expression (edgeR) |
| `R/Behavior_snRNAseq_step_4_activity_score.R` | Step 4 — IEG activity-score analysis |

**Figure scripts**

| Script | Figure(s) |
| --- | --- |
| `R/HY_EA_Rev_Fig_1.R` | Fig. 1 — overview / summary panels |
| `R/HY_EA_Rev_Fig_2_S1-3_Dend.R` | Fig. 2, ED Figs. 1–3 — dendrogram |
| `R/HY_EA_Rev_Fig_2_S1-3_MERFISH.R` | Fig. 2, ED Figs. 1–3 — MERFISH panels |
| `R/HY_EA_Rev_Fig_2_S1-3_UMAPs.R` | Fig. 2, ED Figs. 1–3 — UMAPs / constellation plots |
| `R/HY_EA_Rev_Fig_3_MERFISH.R` | Fig. 3 — Behavior + MERFISH |
| `R/HY_EA_Rev_Fig_3_UpSet.R` | Fig. 3 — UpSet plot of activated cell-type overlaps |
| `R/HY_EA_Rev_Fig_4_MERFISH.R` | Fig. 4 — sex-dominant types, forebrain MERFISH |
| `R/HY_EA_Rev_Fig_6.R` | Fig. 6 — HEAD network |
| `R/HY_EA_Rev_Fig_S4.R` | ED Fig. 4 — transcription-factor expression |
| `R/HY_EA_Rev_Fig_S5-6.R` | ED Figs. 5–6 — anatomical cell-type composition |
| `R/HY_EA_Rev_Fig_S7.R` | ED Fig. 7 — scVI integration diagnostics |
| `R/HY_EA_Rev_Fig_S8.R` | ED Fig. 8 — reference vs. RF-transferred labels |
| `R/HY_EA_Rev_Fig_S9_scVI_pre.R`, `_scVI_post.R` | ED Fig. 9 — scVI prep and RF label transfer |
| `R/HY_EA_Rev_Fig_S12.R` | ED Fig. 12 |
| `R/HY_EA_Rev_Fig_S15.R` | ED Fig. 15 |
| `R/HY_EA_Rev_Fig_S16_IEG_NN.R` | ED Fig. 16 — non-neuronal IEG activity scores |
| `R/HY_EA_Rev_Fig_S16_MERFISH.R` | ED Fig. 16 — non-neuronal MERFISH / proportions |
| `R/HY_EA_Rev_Fig_S17.R` | ED Fig. 17 — gene filtering / behavior DE processing |
| `R/HY_EA_Rev_Fig_S18.R` | ED Fig. 18 — MERFISH analysis |
| `R/HY_EA_Rev_Fig_S19.R` | ED Fig. 19 — MERFISH analysis (proportions, DE) |
| `R/HY_EA_Rev_Fig_S20.R` | ED Fig. 20 — MERFISH analysis |
| `R/HY_EA_Rev_Fig_S21.R` | ED Fig. 21 |
| `R/HY_EA_Rev_Fig_S22.R` | ED Fig. 22 — per-sex cell proportions |

**Helper functions** (`R/Source_file/`): `plot_constellation.R`, `umap.R`,
`reduceDimension_plot.R`, `merfish_plot.R`, `merfish_plot_outline.R`,
`group_dot_plot_legend.R`, `modified_add_group_xpos.R`,
`cal_knn_avg_zscore_dist2cl_centroid_util_DW.R`.

> Each script begins with a header comment describing its purpose. Some Extended
> Data figure descriptions above are brief placeholders — refine as needed.

## scVI integration and label transfer

The `scVI_integration_and_label_transfer/` folder contains the R and Python
code for **scVI integration and label transfer for building the integrative
HY-EA neuronal taxonomy**. It is a mirror of a Code Ocean capsule
(`https://codeocean.allenneuraldynamics.org/capsule/8546569/tree`) hosted on an
internal Allen Neural Dynamics instance that is not publicly reachable, so the
code is included here directly. Paths such as `/data/...` and `/results/...` in
those scripts are the capsule's runtime mount points on Code Ocean. See that
folder's own `README.md` for how the capsule is run.

## Supporting files

The analysis also uses a set of supporting files (color palettes, taxonomy
tables, UMAP coordinates, marker/gene lists, activity-score tables, CCF ontology,
etc.). These are **not committed** to the repository (they are excluded via
`.gitignore`). They are available through the data archive below, or from the
corresponding authors on request.

## Requirements

**MATLAB** — R2020a+ with the Statistics and Machine Learning Toolbox
(`anova1`, `multcompare`, `kruskalwallis`, `tabulate`). Two MATLAB File Exchange
helpers must be on the path: `hex2rgb` and `spider_plot`/`spider_plot_class`;
some plots also use a `cbrewer` palette helper.

**R** — R ≥ 4.0 with Bioconductor. Key packages: `Seurat`, `edgeR`, `MAST`,
`tidyverse`, `ggplot2`, `data.table`, `arrow`. See the `library()` calls and
`R/Source_file/` for the full list. Some `.libPaths()`, `use_condaenv()`, and
`install`/`install_github` lines are commented out — set your own library/conda
paths and install packages as needed.

**Python** (scVI folder) — `scvi-tools`, `scanpy`, `anndata` and dependencies;
see the scVI folder for details.

## Data availability

The data were generated under the BRAIN Initiative Cell Census Network
(BICCN, www.biccn.org, RRID:SCR_015820) and are accessible through the
Neuroscience Multi-omic Data Archive (NeMO, https://nemoarchive.org/) and the
Brain Image Library (BIL, https://www.brainimagelibrary.org/).

- 10x scRNA-seq (AIBS): NeMO, bundle
  `Zeng_transcriptome_Allen_10x_cells_wholebrain_2023`
  (https://data.nemoarchive.org/publication_release/).
- MERFISH (AIBS): BIL, DOI https://doi.org/10.35077/g.610.

All data will also be visualized in the public Allen Brain Cell Atlas.

## Citation

If you use this code, please cite the manuscript above (full citation to be
finalized on publication) and this repository. A machine-readable entry is in
[`CITATION.cff`](CITATION.cff).

## License

Allen Institute Software License (2-clause BSD plus a non-commercial clause).
See [LICENSE](LICENSE). © 2026 Allen Institute.

## Contact

Dong-Wook Kim — dongwook.kim@alleninstitute.org (ORCID:
[0000-0002-5497-5853](https://orcid.org/0000-0002-5497-5853))

Corresponding authors: Hongkui Zeng (hongkuiz@alleninstitute.org),
David J. Anderson (wuwei@caltech.edu).
