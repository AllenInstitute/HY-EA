# Third-party code (GPL-3)

The files in this folder are modified copies of functions from Allen Institute R packages that are
licensed under the GNU General Public License, version 3 (GPL-3). They remain under GPL-3: see
`LICENSE` in this folder (the verbatim text of https://www.gnu.org/licenses/gpl-3.0.txt). The rest of
this repository is under the Allen Institute Software License (top-level `LICENSE`).

Each file starts with a notice that names its origin and says that it was modified for the HY-EA
analyses, as GPL-3 section 5(a) requires.

## scrattch.bigcat/

Upstream: https://github.com/AllenInstitute/scrattch.bigcat (DESCRIPTION: `License: GPL-3`).

| File | Origin (closest upstream version) | Changes for HY-EA | Used by |
|---|---|---|---|
| `reduceDimension_plot.R` | `R/reduceDimension_plot.R`, v0.0.5, commit 90b8e49 | 9 lines differ | figure scripts (UMAP and MERFISH plots), `UMAP_constellation.R`, `gaba_glut_analysis.R` |
| `merfish_plot.R` | `R/merfish_plot.R`, commit 90b8e49 | about 50 lines differ (`plot_sections` options) | MERFISH figure scripts, `gaba_glut_analysis.R`, `plot_merfish.R` |
| `merfish_plot_outline.R` | modified copy of `R/merfish_plot.R`, commit 90b8e49 | CCF outline drawing | MERFISH figure scripts |
| `plot_constellation.R` | `plot_constellation()` in `R/KNN.graph.R`, commit 90b8e49 | about 3% of lines differ | constellation plots (Fig. 2, Fig. 5d-e, ED Fig. 5) |
| `markers.parquet_cloud.R` | adapted from `R/markers.parquet.R` | extensively modified for the Code Ocean capsule | `scVI_capsule` mapping scripts |

## scrattch.mapping/

Upstream: https://github.com/AllenInstitute/scrattch.mapping (DESCRIPTION: `License: GPL-3`).
The HANN code here is a development state that was never released as such; the closest public
commits are listed.

### scrattch.mapping/Step_1/ (mapping run by `Step_1_HY_EA_Beh_snRNA-seq_QC_1st_v2.R`)

Step_1 sources these four files from `fpath_HANN` (set in `Step_0_Initialization.R`). In all four, the
paths of the Allen Institute cluster (113 lines, nearly all in the taxonomy table of `HANN.R`) were
replaced by `path/to/<folder>` placeholders that keep the last folder name. The paper's run uses the
taxonomy `AIT21.0_root_curated` and loads `mfish.genes.curated.rda` (the curated root markers;
`HANN.R`, the two `load()` lines after `if (grepl('root', Taxonomy))`). These data files and the
taxonomy template files are not part of this repository.

| File | Closest public version | Changes for HY-EA |
|---|---|---|
| `HANN.R` | commit 3bc3a29 (2023-07-30; pull-request branch) | `AIT21.0_root_curated` taxonomy and curated root markers |
| `HANN_build.R` | commit 3bc3a29 | `build_train_list_WB21_root_curated` and related additions |
| `HANN_utils.R` | commit d3fa4b6 (2023-10-09, main) | `check_pairs_ds` changed |
| `HANN_prepareTaxonomy.R` | commit e92fac5 (2023-08-24; head of PR #34) | identical apart from whitespace |

### scrattch.mapping/scVI_capsule/ (Code Ocean capsule; mounted at `/code/`)

These four files and `scrattch.bigcat/markers.parquet_cloud.R` belong to the Code Ocean capsule mirrored in
`scVI_integration_and_label_transfer/`, whose scripts source them from `/code/` (the capsule's code folder).
To run the capsule, put them back into that folder.

| File | Closest public version | Changes for HY-EA |
|---|---|---|
| `HANN_utils.R` | `R/HANN_utils.R` at commit d722c0c (2023-06-30, main; merged PR #31) | identical apart from whitespace (one function signature joined onto one line) |
| `HANN_prepareTaxonomy.R` | `R/HANN_prepareTaxonomy.R` at commit d722c0c | adds `run_prepareTaxonomy_from_adata()` (taxonomy from an h5ad); in `prepareTaxonomy()`: default `taxonomy.dir` = `/results/Taxonomies/` (capsule), `mc.cores` argument instead of fixed core counts, `lognormal` argument dropped, `dir.create(recursive=TRUE)`, `sample_cells[cl,200]` corrected to `sample_cells(cl, 200)`, objects freed after use; `run_prepareTaxonomy()` and `rearrange_cl.df()` unchanged |
| `hmapping_util_cloud.R` | the mapping functions of `R/HANN.R` at commit d722c0c (most identical) | `marker_index` passed as an argument instead of loaded from `train.list$MI_FN` (`mapping_on_taxonomy`, `mapping_by_block_serial/parallel`); options `parallel.group.markers` / `parallel.train.dat` and `mc.cores` passed through in `build_marker_index_cl/node_cl/tree_cl`; `NA` -> `NULL` defaults; small changes in `predict_HKNN_cl` and `call_membership_cl`; `cor_ancestor_markers` without the stray `browser()`, `replace_subclass_by_cl` with `Level2_label` handling and `call_ANN_0`, all three as in other public versions of `R/HANN.R` (commits 730f1a4 to 2848e8c, 2023-05-29 to 2023-07-26); adds `build_train_list()` and `correct_index_path()` (capsule paths under `/data/`), not in the public history; includes `rearrange_cl.df()` from `R/HANN_prepareTaxonomy.R` |
| `map_knn_cloud.R` | the kNN helpers of `R/HANN_utils.R` at commit d722c0c (`get_knn`, `get_knn_batch`, `build_train_index_bs`, `map_cells_knn(_bs)`, `l2norm`, `knn_combine`, `batch_process`, `build_train_index`, `z_score`; the last five also exist in scrattch.bigcat/hicat) | reformatted; `get_knn_batch` passes `index`, `build.index` and `transposed` to `get_knn`; `build_train_index_bs` gains a `parallel.train.dat` option (serial loop otherwise); the method `if` chain in `get_knn` rewritten as `if / else if`; `map_cells_knn(_bs)` and `knn_combine` unchanged |

How these were traced (2026-12-15): every function in each file was compared with every version of the same function in the full public history (all branches and pull requests) of scrattch.mapping, scrattch.bigcat and scrattch.hicat. Author of the HANN code: CK Lee, who agreed (2026-12-15) to publishing these files under GPL-3 with this provenance.

## Notice lines at the top of each file

    # Modified from <package> (<file>, commit <sha>), (c) Allen Institute, licensed under GPL-3.
    # Changed for the HY-EA analyses (Kim et al.), 2023-2026. See third_party/README.md and third_party/LICENSE.

The rest of each file is as used for the paper, apart from the path placeholders in `Step_1/`.
