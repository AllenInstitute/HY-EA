# HY-EA

Custom analysis code for the manuscript:

> **Molecular and functional organization of hypothalamus and amygdala neuron types**
>
> Dong-Wook Kim¹, Zizhen Yao¹, Tomomi Karigo²,³, Cindy T. J. van Velthoven¹, Michael Kunst¹,
> Changkyu Lee¹, Ning Wang¹, Delissa McMillen¹, Mengyu Liu², Kathy Y.M. Cheung²,
> Stefanos Stagkourakis², Jineun Kim², Lindsey Salay², Lexi Zichen Zhou², Aliya Abdelhak¹,
> Darren Bertagnolli¹, Tamara Casper¹, Trangthanh Cardenas¹, Rushil Chakrabarty¹,
> Lindsey Ching¹, Michael Clark¹, Scott Daniel¹, Rebecca Ferrer¹, Jessica Gloe¹, Jeff Goldy¹,
> Junitta Guzman¹, Windy Ho¹, Katelyn James¹, Atlas Jordan¹, Madhav Kannan¹, Naomi Martin¹,
> Rachel McCue¹, Emma Meyerdierks¹, Josh Nagra¹, Beagan Nguy¹, Una Noski¹, Paul Olsen¹,
> Elliot Phillips¹, Jacob Quon¹, Dana Rocha¹, Augustin Ruiz¹, Eric Thorland¹, Michael Tieu¹,
> Amy Torkelson¹, Alex Tran¹, Anish Bhaswanth Chakka¹, Lauren Kruse¹, Jeanelle Ariza Torres¹,
> Nick Dee¹, Jack Waters¹, Lydia Ng¹, Kimberly A. Smith¹, Bosiljka Tasic¹,
> David J. Anderson²\*, and Hongkui Zeng¹,⁴\*
>
> ¹ Allen Institute, Brain Science, Seattle, WA, USA<br>
> ² Howard Hughes Medical Institute, TianQiao and Chrissy Chen Institute for Neuroscience,
> Division of Biology and Biological Engineering, California Institute of Technology,
> Pasadena, CA, USA<br>
> ³ Kennedy Krieger Institute, The Solomon H. Snyder Department of Neuroscience, Johns Hopkins
> School of Medicine, Baltimore, MD, USA<br>
> ⁴ Department of Biochemistry, University of Washington School of Medicine, Seattle, WA, USA<br>
> \* Corresponding authors (see [Contact](#contact))
>
> _Nature_ (in revision, 2026). The DOI will be added on publication.

**HY-EA** = the **hy**pothalamus and **e**xtended **a**mygdala. The HY-EA atlas is built on the
AIT21 taxonomy of the Allen Brain Cell Whole Mouse Brain (ABC-WMB) atlas and covers its
classes 11–16. HEAD = the Hypothalamic-Extended Amygdala Distributed network.

This repository holds the **R**, **MATLAB** and **Python** code used for data analysis
and figure generation. Figure numbers below (Fig., Extended Data (ED) Fig. and
Supplementary (Suppl.) Fig.) follow the final manuscript.

## Abstract

The hypothalamus (HY) and extended amygdala (EA) form interconnected circuits that control
innate behaviors and physiological homeostasis. These circuits are complex, yet a
comprehensive characterization of their cellular composition is lacking despite
transcriptomic profiling of multiple individual HY-EA areas. Here, we integrate our
transcriptomic and spatial reference cell atlas with 27 published external single
cell/nucleus RNA-sequencing (sc/snRNA-seq) datasets and a new snRNA-seq dataset we
generated from mice performing seven innate behaviors. By doing so, we present a
comprehensive transcriptomic atlas of HY-EA neuronal cell types with 6 classes, 73
subclasses, 299 supertypes and 1,404 clusters, map their spatial organization, and
identify many cell types associated with mating, aggression, predator-defense or feeding
behaviors based on systematic immediate early gene (IEG) expression analyses. Our
functional annotations further reveal sex-dominant cell types located in specific HY-EA
areas and preferentially activated in sexually dimorphic behaviors, a surprisingly high
degree of transcriptomic similarity between anatomically neighboring glutamatergic and
GABAergic types in HY-EA, and shared neuronal types present in anatomically distant but
topographically interconnected HY-EA areas that are active during social or defensive
behaviors, suggesting possible common developmental origins and/or coordinated functional
relationships between transcriptomically related neuron types. Overall, our study
establishes a comprehensive and integrated framework to reveal the molecular, anatomical
and functional organization of cell types in the HY-EA circuits, which will facilitate
deep investigations of their diverse behavioral and physiological roles.

## Code for the final revision

The final revision (October–November 2026) changed several analyses. Their code is in:

- `R/final_revision/`: the R pipeline of the final revision, Step_1 to Step_7, as run on
  the Allen Institute cluster. `1_data_prep/` holds QC and HANN mapping of the behavior
  snRNA-seq data and the inputs for scVI integration (6,000 highly variable genes).
  `2_label_transfer_QC/` holds random forest (RF) label transfer and the QC of its labels:
  distance to the reference cluster centroid, averaged over 15 nearest neighbors found by
  HNSW search with BiocNeighbors and z-scored within supertype. `3_DEG/` holds pseudo-bulk
  DEGs between behavioral conditions (edgeR called directly). `4_activity_score/` holds
  the activity scores per cell and their robustness to the composition of the IEG set;
- `Matlab/AS_v2/`: functions for the differential activity-score analysis, i.e.
  benchmarking of IEG sets, scores and effect-size cutoffs, the cell-level and
  replicate-level tests (where P values are adjusted, Benjamini–Hochberg with its own
  function, `AS_lib.bh`) and the robustness analyses. `Matlab/AS_v2/README.md` documents
  them in detail;
- `Matlab/final_revision/`: the MATLAB scripts of the final revision.
  `HY_EA_submission_4_pre_v2.m` sets up the shared workspace. `run_AS_activity_v2.m`
  (neurons) and `run_AS_activity_NN.m` (non-neuronal cells) run `Matlab/AS_v2` with the
  settings used in the paper and export the tables for the activity-score figures.
  `HY_EA_Rev_Fig_S14_v1.m`, `HY_EA_Rev_Fig_S17_v3.m` and `HY_EA_Rev_Fig_S19_v1_short.m`
  make ED Figs 11, 14 and 16c–d. `Rebuttal_AS_gene_sub.m` tests the activity-score calls
  with random subsets of the IEG set;
- `R/behavior_MERFISH/`: the behavior MERFISH pipeline before the figures: the input of its
  scVI integration, RF label transfer and mapping QC (the scVI training script is in
  `scVI_integration_and_label_transfer/`);
- `Python/`: cross-modal enrichment of Fos responses (behavior snRNA-seq vs. behavior
  MERFISH);
- `third_party/`: modified copies of GPL-3 code from the scrattch.mapping and scrattch.bigcat
  packages (HANN mapping and plotting helpers), under their own licence (see [License](#license));
- `envs/cirro38.yml`: the conda environment that the R pipeline calls through reticulate.

Scripts of the July 2026 version of this repository that the final revision replaced
are in [`superseded/`](superseded/README.md). They are kept for the record only and are
not needed to reproduce the final results.

### Analyses and code

| Analysis | Code |
| --- | --- |
| Session setup of the R pipeline: packages, folder paths, taxonomy tables, IEG and other gene lists, condition and ROI levels | `R/final_revision/Step_0_Initialization.R` (lines 1–105) |
| Summary numbers: overlap of the IEG sets (Venn diagram); replicates, libraries and cells per condition and ROI; genes and UMIs per AIT21 reference cell; sequencing depth of the behavior libraries | `R/final_revision/Step_0_Initialization.R` (lines 161–243) |
| Behavior snRNA-seq: QC, HANN mapping and filtering of neurons and non-neuronal cells | `R/final_revision/1_data_prep/Step_1_HY_EA_Beh_snRNA-seq_QC_1st_v2.R`, `Step_2_HY_EA_Beh_snRNA-seq_QC_2nd_v2.R` |
| Hierarchical (HANN) mapping to reference clusters | behavior snRNA-seq: `Step_1_HY_EA_Beh_snRNA-seq_QC_1st_v2.R` with `third_party/scrattch.mapping/Step_1/`; `scVI_integration_and_label_transfer/` (`run_HANN_mapping.R`; its helpers are in `third_party/`) |
| scVI inputs: AIT21 reference, behavior snRNA-seq and external datasets | `R/final_revision/1_data_prep/Step_3_scVI_data_prep_v3.R`; helpers in the same folder: `check_external_genes.R`, `aggregate_external_fixed.R`, `read_h5ad_parts.R`, `h5ad_to_seurat.R`, `add_obsm.R` |
| scVI input: 6,000 highly variable genes, with dataset as the batch key | Case #1 of `R/final_revision/1_data_prep/Step_3_scVI_data_prep_v3.R`; per-dataset inputs: `R/HY_EA_Rev_Fig_S9_scVI_pre.R` |
| scVI training | `scVI_integration_and_label_transfer/run_scVI_AIT21.py` (Code Ocean capsule, run 1928171); see `scVI_integration_and_label_transfer/README.md` |
| RF label transfer (100 trees; up to 500 reference cells per cluster, seed 1) | `R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R` (calls `scVI_integration_and_label_transfer/run_RF.py`) |
| Mapping quality: Euclidean distance to the reference cluster centroid, averaged over 15 nearest neighbors (HNSW search) and z-scored within supertype | `R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R` with `cal_knn_avg_zscore_dist2cl_centroid_util_new.R`; `repair_zscores.R` recomputes the z-scores of saved results without a new kNN search |
| UMAPs before and after scVI integration (uwot) | `R/final_revision/1_data_prep/umap_pipeline.R` |
| Activity scores per cell (seven scores) | `R/final_revision/4_activity_score/Step_6_AS_benchmarking_v3.R` (neurons; the commented input lines at its top switch it to non-neuronal cells, all or per ROI) |
| Benchmarking of IEG sets, scores and effect-size cutoffs | `Matlab/AS_v2/AS_benchmark.m`, `AS_benchmark_figures.m`, run by `Matlab/final_revision/run_AS_activity_v2.m` |
| Cell-level and replicate-level differential activity-score tests | `Matlab/AS_v2/AS_activity.m`, `AS_lib.m`, run by `Matlab/final_revision/run_AS_activity_v2.m` (neurons) and `run_AS_activity_NN.m` (non-neuronal cells) |
| Robustness of the calls: agreement of the two tests, nearby specifications, random subsets of the IEG set, nested cross-validation of the benchmark | `Matlab/AS_v2/AS_mode_agreement.m`, `AS_activity_compare.m`, `AS_call_support.m`, `AS_subsample_support.m`, `AS_lopo.m`; `R/final_revision/4_activity_score/Step_7_AS_IEG_subsampling.R`; `Matlab/final_revision/HY_EA_Rev_Fig_S14_v1.m`, `Rebuttal_AS_gene_sub.m` |
| DEGs between behavioral conditions (pseudo-bulk, edgeR) | `R/final_revision/3_DEG/Step_5_DEG_v2.R`, `volcano_plot.R`; gene filtering and counts: `Matlab/final_revision/HY_EA_Rev_Fig_S17_v3.m` |
| Behavior MERFISH: scVI input (491 genes) and integration with the reference | `R/behavior_MERFISH/prepare_data_MERFISH_scVI.R`; `scVI_integration_and_label_transfer/run_scVI_AIT21_MERFISH.py` |
| Behavior MERFISH: RF label transfer (supertype level; 200 trees, up to 3,000 reference cells per supertype, seed 1) and mapping QC (z-scored distance to the supertype median) | `R/behavior_MERFISH/map_Ref_onto_Query_RF_MERFISH.R`; `R/behavior_MERFISH/run_cal_knn_avg_zscore_MERFISH.R` with `cal_knn_avg_zscore_dist2cl_centroid_util.R` |
| Behavior MERFISH: QC, normalization, cell filter (RF probability > 0.35, z-score < 1.25), list of testable supertypes and Fos DE (Wilcoxon rank-sum test) | `R/HY_EA_Rev_Fig_S18_19_MERFISH.R`; figure panels: `R/HY_EA_Rev_Fig_S18.R`, `R/HY_EA_Rev_Fig_S19.R`; comparison with snRNA-seq: `Matlab/final_revision/HY_EA_Rev_Fig_S19_v1_short.m` |
| Cross-modal enrichment of Fos responses | `Python/cross_modal_enrichment.py` |
| De novo clustering of behavior snRNA-seq neurons | `R/HY_EA_Rev_Fig_S12.R` |
| Similarity of glutamatergic and GABAergic clusters (TF markers; Jaccard–Louvain groups) | `R/gaba_glut_analysis.R`, then `R/UMAP_constellation.R` and `R/plot_merfish.R` |

The scripts in `R/final_revision/` are the versions run on the Allen Institute cluster.
When they were added to this repository, their paths were replaced by `path/to/...`, the
run settings below were set to the paper's run, and notes marked `NOTE` were added at the
ends of some lines, so the line numbers are those of the versions that ran.

- **Step_0.** Run lines 1–105 of `Step_0_Initialization.R` at the start of each R
  session, before a Step script. They load the packages, set the folder paths, bind
  reticulate to the `cirro38` conda environment, and define what the Step scripts use but
  do not create: the taxonomy tables (including `anno.df.all`), the IEG lists,
  `genes.IEGs`, `genes.sex`, `genes.qc`, `Behav.levels`, `roi.levels`, `roi_d.levels`,
  `select.class.HY_EA` and `select.class.NN`. The cluster run read the taxonomy tables
  from two Google Sheets; their links are placeholders here (`ssw`, `ssr`).
- **scVI run.** The line `dat.name = ...; gname.scVI = ...; model.scVI = ...` selects the
  scVI run. Step_0, Step_3 to Step_7 and the MATLAB setup
  (`Matlab/final_revision/HY_EA_submission_4_pre_v2.m`) select the paper's run,
  `F_xlarge_HVG` (`dat.name = "F"`, `gname.scVI = "HVG"`, `model.scVI = "xlarge"`); the
  commented alternatives select other runs. In Step_3, Case #1 makes the 6,000-HVG input
  and saves the list of the 6,000 genes (line 198, commented out in the cluster run).
  Case #2, which made the marker-gene input of another run, is commented out.
- **Step_4.** The RF step loops over all query datasets.
- **Step_5.** Run once for each cell-type level, `ind_COI` = 1, 2 and 3 (subclass,
  supertype and cluster). Its last block (lines 213–219) reads the results of all three.
- **Step_6.** `scores_to_run <- NULL` computes all seven scores. A subset, for example
  `"AS_SCT_PCA_all"`, adds those scores to existing score files.
- **Sections run more than once.** Step_1 maps one dataset at a time (`i<-7` before the
  HANN mapping); run lines 80–104 for datasets 1 to 7. In Step_1 and Step_2, the sections
  marked Case #1 (HY-PAL, anterior) and Case #2 (HY-STR, posterior) are run in turn, once
  per region, each with its own lines. In Step_2, lines 128–129 are uncommented in the
  Case #1 pass, which ends there; the Case #2 pass runs to the end, and lines 135 and 141
  merge the two regions.
- **File names.** As saved, two inputs do not have the names under which the previous
  step writes them. Step_3 reads `Multiome_behavior_HY_EA_F.h5ad` (line 168), which its
  line 24 writes as `Multiome_behavior_HY_EA.h5ad`. Step_4 reads `Neuron_F.HY_EA_F.rda`
  (line 259), which Step_2 writes as `Neuron_F.HY_EA.rda` (line 266). Rename the files,
  or change these lines, so that they match. Step_4 also reads `HY_EA.AIT21_all_F.rda`
  (line 170), which its commented-out lines 161–168 write; uncomment them for a first run.
- **Python.** Step_3 (anndata, Scanpy) and Step_4 (`run_RF.py`: scikit-learn,
  imbalanced-learn) call Python through reticulate. Step_0 binds reticulate to the
  `cirro38` conda environment (`envs/cirro38.yml`, linux-64, exact versions); Step_4 binds it
  again and checks that it has imbalanced-learn. Create it with
  `conda env create -f envs/cirro38.yml`.
- **Helper files.** Step_1 sources `HANN.R`, `HANN_build.R`, `HANN_utils.R` and
  `HANN_prepareTaxonomy.R` from `fpath_HANN`, set in Step_0 to
  `third_party/scrattch.mapping/Step_1/` (lines 75–78; the cluster run read them from
  `fpath_R/Mapping/`). Step_4 sources `R_Util_DW.R` (`2_label_transfer_QC/`; its
  `fill_labels()` is not called), `read_h5ad_parts.R` (`1_data_prep/`) and
  `cal_knn_avg_zscore_dist2cl_centroid_util_new.R` (`2_label_transfer_QC/`) from `fpath_R`,
  and `run_RF.py` from `scVI_integration_and_label_transfer/` (lines 8–9). Copy the helpers
  into one folder for `fpath_R`, or edit the lines. Lines 90–91 of Step_4 (commented out)
  name an older helper that was not used for the final results.
- **Mapping-quality z-scores.** Step_4 clips the z-scores at 5 (line 153);
  `repair_zscores.R` clips them at 3.5.

## Repository layout

```
.
├── LICENSE                 # Allen Institute Software License (2-clause BSD + non-commercial clause)
├── CITATION.cff
├── .zenodo.json            # metadata of the Zenodo archive
├── envs/cirro38.yml        # conda environment called through reticulate (+ package inventories)
├── R/
│   ├── Fig_pre_DW.R        #   setup for the older figure scripts in R/; run first
│   ├── HY_EA_Rev_Fig_*.R   #   figure scripts (file names keep an earlier figure numbering; see tables)
│   ├── gaba_glut_analysis.R, UMAP_constellation.R, plot_merfish.R  # Fig. 5, ED Fig. 19
│   ├── tables/             #   cell-type lists read by three figure scripts
│   ├── Source_file/        #   helper functions sourced by the R scripts (+ run_umap.py)
│   ├── behavior_MERFISH/   #   behavior MERFISH: scVI input, RF label transfer, mapping QC
│   └── final_revision/     #   R pipeline of the final revision (Step_0 to Step_7)
│       ├── Step_0_Initialization.R  # session setup (packages, paths, taxonomy, gene lists); summary numbers
│       ├── 1_data_prep/          # Step_1-3: QC and HANN mapping of behavior snRNA-seq; scVI inputs
│       ├── 2_label_transfer_QC/  # Step_4: RF label transfer; mapping-quality z-scores
│       ├── 3_DEG/                # Step_5: pseudo-bulk DEGs (edgeR)
│       └── 4_activity_score/     # Step_6-7: activity scores; IEG-subset robustness
├── Matlab/
│   ├── HY_EA_Rev_ED_Fig_8.m  # agreement between reference and published annotations (printed values only)
│   ├── AS_v2/              #   differential activity-score analysis (MATLAB R2026a)
│   └── final_revision/     #   setup, AS_v2 runs and figure scripts of the final revision
├── Python/                 #   Python scripts
├── scVI_integration_and_label_transfer/
│                           #   Code Ocean capsule mirror: HANN mapping, scVI training (R + Python), run_RF.py
├── third_party/            #   GPL-3 code modified from scrattch.mapping and scrattch.bigcat (own LICENSE)
└── superseded/             #   scripts replaced in the final revision (not used for the final results)
```

## Figures and scripts

Script file names keep the figure numbering of an earlier version (for example,
`R/HY_EA_Rev_Fig_S18.R` makes panels of ED Fig. 15). The second line of each script gives
its figures in the final numbering.

| Figure | Script(s) |
| --- | --- |
| Fig. 1a (UMAP) | `R/HY_EA_Rev_Fig_2_S1-3_UMAPs.R` |
| Fig. 1f | `R/HY_EA_Rev_Fig_1.R` |
| Fig. 2a; ED Figs 1a, 2a and 3a | `R/HY_EA_Rev_Fig_2_S1-3_Dend.R` |
| Fig. 2b–g; ED Figs 1b–d, 2b–d and 3b–d | `R/HY_EA_Rev_Fig_2_S1-3_UMAPs.R` |
| Fig. 3a–b | `R/HY_EA_Rev_Fig_3_UpSet.R` |
| Fig. 3c–d | `R/HY_EA_Rev_Fig_3_MERFISH.R` (female sexual behavior) |
| Differential activity scores of Fig. 3, Fig. 4d, Fig. 6a and ED Figs 10 and 12 | scores: `R/final_revision/4_activity_score/Step_6_AS_benchmarking_v3.R`; tests: `Matlab/AS_v2/`, run by `Matlab/final_revision/run_AS_activity_v2.m` |
| Fig. 4a (counts) | `Matlab/final_revision/HY_EA_submission_4_pre_v2.m` |
| Fig. 4c | `R/HY_EA_Rev_Fig_4_MERFISH.R` |
| Fig. 5a–b | `R/gaba_glut_analysis.R` |
| Fig. 5d–e | `R/UMAP_constellation.R` (after `gaba_glut_analysis.R`) |
| Fig. 6a (CCF heatmap) and 6b | `R/HY_EA_Rev_Fig_6.R` |
| ED Figs 1e, 2e and 3e | `R/HY_EA_Rev_Fig_2_S1-3_MERFISH.R` |
| ED Fig. 4b–c | `R/HY_EA_Rev_Fig_S4.R` |
| ED Fig. 5a; Suppl. Fig. 1 | `R/HY_EA_Rev_Fig_S5-6.R` |
| ED Fig. 6a | `R/final_revision/1_data_prep/umap_pipeline.R`, called by `R/HY_EA_Rev_Fig_S7_v2.R` |
| ED Fig. 6b–c (RF probabilities and z-scored distances) | values: `R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R`; plots: `R/HY_EA_Rev_Fig_S7_v2.R` |
| ED Figs 7–8 (confusion matrices) | `R/HY_EA_Rev_Fig_S9_10_v1.R` (cell-type lists: `R/tables/ref_cl_F.csv`, `query_cl_F.csv`) |
| ED Fig. 9c–d (cells and neurons retained by QC) | `R/final_revision/1_data_prep/Step_1_HY_EA_Beh_snRNA-seq_QC_1st_v2.R`, `Step_2_HY_EA_Beh_snRNA-seq_QC_2nd_v2.R` |
| ED Fig. 11 | `Matlab/final_revision/HY_EA_Rev_Fig_S14_v1.m`; robustness functions in `Matlab/AS_v2/` |
| ED Fig. 13a | tests and dot plots: `Matlab/final_revision/run_AS_activity_NN.m`; inputs: `R/HY_EA_Rev_Fig_S16_v3.R` (cell types, metadata) and `R/final_revision/4_activity_score/Step_6_AS_benchmarking_v3.R` (scores; non-neuronal input lines) |
| ED Fig. 13b–e | `R/HY_EA_Rev_Fig_S16_v3.R` |
| ED Fig. 14 | `R/final_revision/3_DEG/Step_5_DEG_v2.R`; `Matlab/final_revision/HY_EA_Rev_Fig_S17_v3.m` |
| ED Fig. 15b–c | `R/HY_EA_Rev_Fig_S18.R` (input objects: `R/HY_EA_Rev_Fig_S18_19_MERFISH.R`, `R/behavior_MERFISH/`) |
| ED Fig. 16a–b | `R/HY_EA_Rev_Fig_S19.R` |
| ED Fig. 16c–d | Fos DE: `R/HY_EA_Rev_Fig_S18_19_MERFISH.R`; plots: `Matlab/final_revision/HY_EA_Rev_Fig_S19_v1_short.m`; enrichment statistics (16d): `Python/cross_modal_enrichment.py` |
| ED Fig. 17 | `R/HY_EA_Rev_Fig_S21.R` |
| ED Fig. 18a–c (river plots) | `R/HY_EA_Rev_Fig_S22_v2.R` (cell-type list: `R/tables/info_source.csv`) |
| ED Fig. 19 | `R/plot_merfish.R` (after `UMAP_constellation.R`) |
| Suppl. Fig. 2 | `R/HY_EA_Rev_Fig_S8_v3.R` |
| Suppl. Fig. 3 | `R/HY_EA_Rev_Fig_S12.R` |
| Suppl. Fig. 6 | `R/HY_EA_Rev_Fig_S20.R` |

## Data paths

Scripts read and write data through **placeholder paths written as `path/to/...`**
(for example `read.csv("path/to/st.df.act_rf.csv")`). Edit them to point at your local
copies of the data before running. Input and intermediate data are not stored in this
repository; see *Data availability* and *Supporting files*. Paths such as `/data/...`,
`/results/...`, `/code/...` and `/root/capsule/...` are the runtime paths of Code Ocean
capsules.

The scripts are run interactively and share a workspace:

- **R.** For the figure scripts in `R/`, run `R/Fig_pre_DW.R` first. It loads the
  packages, taxonomy tables, gene lists (including the IEG sets) and reference objects
  that they use. For the scripts in `R/final_revision/`, run lines 1–105 of
  `R/final_revision/Step_0_Initialization.R` first instead. It also sets `fpath_out_new`
  (the project folder that holds `Data/` and `Analysis/`) and `fpath_R` (the folder of
  the R helper files).
- **MATLAB.** Add `Matlab/AS_v2` to the path and set the project folder in
  `AS_lib.paths()`, or pass the input files as options (see `Matlab/AS_v2/README.md`).
  In `Matlab/final_revision/`, run `HY_EA_submission_4_pre_v2.m` first: it sets the
  project folder (`fpath`) and loads the workspace that the other scripts use
  (`run_AS_activity_NN.m` sets up its own).

Scripts added for the code deposit (December 2026):

- **Final figure scripts.** `HY_EA_Rev_Fig_S7_v2.R`, `S8_v3.R`, `S9_10_v1.R`, `S16_v3.R`,
  `S22_v2.R` and `HY_EA_Rev_Fig_S18_19_MERFISH.R` need `R/final_revision/Step_0_Initialization.R`,
  including its MERFISH lines after line 105, instead of `Fig_pre_DW.R`. The first five read the
  RF labels from `HY_EA.AIT21_all.rda`, saved by Step_4. Copy `R/tables/ref_cl_F.csv` and
  `query_cl_F.csv` into the working folder of `S9_10_v1.R` (`Fig_S9_10/`), and
  `R/tables/info_source.csv` into that of `S22_v2.R` (`Fig_S22/`). `S16_v3.R` writes the
  non-neuronal tables to `Data/csv/...`; `run_AS_activity_NN.m` reads the same files from
  `Analysis/csv/...`.
- **Fig. 5 and ED Fig. 19.** Run `gaba_glut_analysis.R`, `UMAP_constellation.R` and
  `plot_merfish.R` in this order, after lines 1–105 of Step_0. The similarity is computed over
  all glutamatergic and GABAergic clusters of the whole brain; the figures highlight HY-EA.
  `plot_merfish.R` uses the Louvain group numbers of the saved `cross.class.cor.df.rda`
  (deposited with the data), which a new Louvain run may renumber.
- **Behavior MERFISH.** Run `R/behavior_MERFISH/prepare_data_MERFISH_scVI.R`, then
  `scVI_integration_and_label_transfer/run_scVI_AIT21_MERFISH.py` (Code Ocean),
  `map_Ref_onto_Query_RF_MERFISH.R`, `run_cal_knn_avg_zscore_MERFISH.R` and
  `R/HY_EA_Rev_Fig_S18_19_MERFISH.R`. The RF and kNN-QC scripts write files with the suffix
  `_nsub_3000`; for the paper these were renamed by hand to the names without the suffix that
  the figure scripts load. The output names of `HY_EA_Rev_Fig_S18_19_MERFISH.R` differ
  slightly from those that `cross_modal_enrichment.py` and the S19 MATLAB script read (see
  its header).
- **GPL-3 helpers.** The plotting helpers `reduceDimension_plot.R`, `merfish_plot.R`,
  `merfish_plot_outline.R` and `plot_constellation.R` are in `third_party/scrattch.bigcat/`
  (`fpath_bigcat` in Step_0). The older figure scripts source them as `path/to/...` or from the
  working folder.
- **UMAPs.** `R/Source_file/umap.R` calls `R/Source_file/run_umap.py` (written as
  `path/to/run_umap.py`) through `system()`; it needs Python with umap-learn 0.5.6.

## Supporting files

The analysis also uses supporting files: color palettes, taxonomy tables, UMAP
coordinates, marker and gene lists, activity-score tables, the CCF ontology and similar.
They are **not committed** to the repository (`.gitignore` excludes them). They are
available through the data archives below, or from the corresponding authors on request.

## Requirements and software versions

**MATLAB R2026a** with the **Statistics and Machine Learning Toolbox** (v26.1) is
required for `Matlab/AS_v2/`, which was written and run in R2026a. It uses `anova1`,
`multcompare`, `meanEffectSize`, `ranksum`, `ttest2`, `tcdf` and `corr`.

MATLAB scripts in `Matlab/final_revision/` also use `brewermap` and `hex2rgb` from the MATLAB
File Exchange.

**R 4.3.3** with Bioconductor 3.18. Set your own R library and conda paths where the
scripts have `.libPaths()` or `use_condaenv()` lines. Install Libra from GitHub with
`remotes::install_github("neurorestore/Libra@7212a37")`, the version current when the
sDEGs were computed in 2023; `install.packages("Libra")` installs an unrelated CRAN
package with the same name.

**Python.** Separate environments were used for scVI (scvi-tools), the RF label transfer
(scikit-learn and imbalanced-learn), UMAP (umap-learn) and the cross-modal enrichment
(NumPy, pandas, SciPy and statsmodels; statsmodels computes only a Mantel–Haenszel
column that is not reported). The environment called through reticulate (Step_1, Step_3,
Step_4 and the behavior MERFISH scripts) is `envs/cirro38.yml`.

The versions below are those used for the analyses in the manuscript. They match the
manuscript's Reporting Summary.

| Software | Version | Used for |
| --- | --- | --- |
| R / Bioconductor | 4.3.3 / 3.18 (R 4.3.0 for analyses run in 2023 to mid-2024) | all R code |
| Seurat / SeuratObject | 5.0.3 / 5.0.1 | normalization, PCA, clustering, JackStraw, FindMarkers; activity scores |
| sctransform | 0.4.1 | SCTransform |
| clusterCrit | 1.3.0 | choice of clustering resolution (`intCriteria`) |
| scrattch.hicat | 1.0.0 (commit 7f87814; https://github.com/AllenInstitute/scrattch.hicat) | cell subsampling and helper functions |
| scrattch.bigcat | 0.0.5 (commit 90b8e49; https://github.com/AllenInstitute/scrattch.bigcat) | principal components for UMAP, constellation plots (`plot_constellation`), marker-gene selection (`select_N_markers`) |
| igraph |  | Jaccard–Louvain clustering of the glutamatergic–GABAergic similarity graph (`graph.adjacency`, `cluster_louvain`; `jaccard()` from scrattch.bigcat) |
| ComplexHeatmap |  | UpSet plots and clustered heatmaps (Fig. 3) |
| uwot | 0.2.2 | UMAPs before and after scVI integration (ED Fig. 6a) |
| BiocNeighbors | 1.20.2 | HNSW nearest-neighbor search |
| edgeR | 4.0.16 | DEGs between behavioral conditions (edgeR called directly) |
| edgeR + Libra | 3.42 + 1.0.0 (https://github.com/neurorestore/Libra) | sDEGs (computed in 2023) |
| mixOmics | 6.26.0 | sPLS-DA activity score |
| AUCell / UCell | 1.24.0 / 2.6.2 | rank-based activity scores |
| MATLAB + Statistics and Machine Learning Toolbox | R2026a + 26.1 | `Matlab/AS_v2/` |
| Python + scvi-tools | 3.11 + 1.0.4 | scVI training (`run_scVI_AIT21.py`; behavior MERFISH: `run_scVI_AIT21_MERFISH.py`, scvi-tools 1.0.4) |
| Python + Scanpy | 3.8.16 + 1.9.6 | selection of 6,000 highly variable genes |
| Python + scikit-learn + imbalanced-learn | 3.8.16 + 1.3.2 + 0.12.4 | RF label transfer (`run_RF.py`; 100 trees; behavior MERFISH: 200 trees) |
| Python + umap-learn | 3.11 + 0.5.6 | UMAPs of Fig. 1a, Fig. 2 and ED Figs 1–3 (`run_umap.py`) |
| Python + SciPy | 3.12.2 + 1.13.1 | cross-modal enrichment tests |

Other software used in the study but not called by this code is listed with versions in
the Methods and the Reporting Summary: Cell Ranger; a modified DoubletFinder in
scrattch.hicat 1.0.9 (dev_zy branch), which made the doublet scores of the sample tables
that Step_1 reads; Vizgen software; Cellpose; Solo; MapMyCells; and GraphPad Prism.

## Data availability

As given in the Data Availability statement of the manuscript:

- **Reference atlas.** The HY-EA reference atlas is classes 11–16 (cell-set accessions
  `CS20230722_CLAS_11` to `CS20230722_CLAS_16`; Supplementary Table 2) of the ABC-WMB
  taxonomy (CCN202307220).
- **ABC-WMB 10x scRNA-seq.** FASTQ files: NeMO (https://assets.nemoarchive.org/dat-qg7n1b0),
  GEO (GSE246717) and BioProject (PRJNA1030397). Processed data: Allen Brain Cell Atlas
  (ABC Atlas; RRID:SCR_024440; https://brain-map.org/bkp/explore/abc-atlas), data products
  WMB-10Xv2, WMB-10Xv3, WMB-10X and WMB-taxonomy, with access instructions at
  https://github.com/AllenInstitute/abc_atlas_access.
- **ABC-WMB reference MERFISH.** Brain Image Library (BIL), dataset ace-den-fix, specimen
  638850, in collection https://doi.org/10.35077/g.610. Processed cell metadata and Common
  Coordinate Framework (CCF) coordinates: ABC Atlas data products MERFISH-C57BL6J-638850
  and MERFISH-C57BL6J-638850-CCF. Imputed gene expression: MERFISH-C57BL6J-638850-imputed
  (https://github.com/AllenInstitute/abc_atlas_access/tree/main/descriptions).
- **Behavior snRNA-seq (this study; 10x Multiome, 154 libraries from 40 mice).** Raw reads
  (FASTQ files of the RNA libraries) and processed gene-by-nucleus count matrices with
  nucleus metadata: NeMO collection nemo:col-5047rr4
  (https://assets.nemoarchive.org/col-5047rr4). Metadata of the 504,468
  quality-control-passed neurons are also in Supplementary Table 6.
- **Forebrain and behavior MERFISH (this study).** Processed data (cell-by-gene matrices,
  cell coordinates and cell-type labels): NeMO collection nemo:col-5047rr4. The 500-gene
  MERFISH panel is in Supplementary Table 11.
- **Published datasets.** The 27 published single-cell or single-nucleus RNA-seq datasets
  are listed with their references in Supplementary Table 5.
- **Genome and anatomy references.** Reads were aligned to the mouse reference
  transcriptome GENCODE M21 (GRCm38.p6; https://www.gencodegenes.org/mouse/release_M21.html;
  NCBI assembly GCA_000001635.8). Brain regions, dissection regions of interest and MERFISH
  section positions follow the Allen Mouse Brain Common Coordinate Framework version 3
  (CCFv3; RRID:SCR_020999; https://atlas.brain-map.org/; HY-EA regional ontology in
  Supplementary Table 1).

Cell-type annotations with cell-set accession IDs (Supplementary Table 2), marker genes
(Supplementary Table 3), CCF registration results (Supplementary Table 4), external-dataset
information (Supplementary Table 5) and the results of the differential activity and
expression analyses (Supplementary Tables 7–10 and 12) are provided with the paper, as are
the source data. No data are restricted or available only on request.

## Author contributions

From the manuscript; initials refer to the author list above.

- **Conceptualization:** H.Z., D.J.A.
- **Data analysis lead and coordination:** D.-W.K.
- **Data generation (behavior Multiome):** D.-W.K., T.K., M.L., K.Y.M.C., S.S., J.K., L.S., L.Z.Z., A.A., D.B., T. Casper, T. Cardenas, M.C., R.F., J. Gloe, J. Guzman, W.H., K.J., A.J., M. Kannan, R.M., E.M., U.N., E.P., E.T., M.T., A. Torkelson, A. Tran, N.D., K.A.S., D.J.A., H.Z.
- **Data processing and analysis (sc/snRNA-seq):** D.-W.K., Z.Y., C.T.J.vV., C.L., N.W., R.C., J. Goldy, B.N., D.R., A.B.C., K.A.S., B.T., D.J.A., H.Z.
- **Data generation, processing and analysis (MERFISH):** D.-W.K., Z.Y., T.K., M. Kunst, D.M., L.C., S.D., N.M., J.N., P.O., J.Q., A.R., J.A.T., J.W., L.N., D.J.A., H.Z.
- **Project management:** L.K., K.A.S.
- **Management and supervision:** Z.Y., M. Kunst, D.M., A.B.C., J.A.T., N.D., J.W., L.N., K.A.S., B.T., D.J.A., H.Z.
- **Manuscript writing and figure generation:** D.-W.K., Z.Y., C.T.J.vV., D.J.A., H.Z.
- **Manuscript review and editing:** D.-W.K., Z.Y., T.K., C.T.J.vV., M. Kunst, L.N., B.T., D.J.A., H.Z.

## Funding and acknowledgements

This study was supported by the Allen Institute and by National Institutes of Health (NIH)
grants U19MH114830 to H.Z. and D.J.A., U01MH130962 to H.Z., and R01MH070053, R01MH123612
and R01NS123916 to D.J.A. D.J.A. is an Investigator of the Howard Hughes Medical
Institute. The content is solely the responsibility of the authors and does not
necessarily represent the official views of NIH and its subsidiary institutes.

We are grateful to the Transgenic Colony Management, Lab Animal Services, Molecular
Biology and Histology teams at the Allen Institute for technical support. The authors
thank the Allen Institute founders, P. G. Allen and J. Allen, for their vision,
encouragement, and support.

## Citation

If you use this code, please cite the manuscript above (full citation to be
finalized on publication) and this repository. A machine-readable entry is in
[`CITATION.cff`](CITATION.cff). Releases of this repository are archived on Zenodo, which
assigns each release a DOI; the DOI of the release cited in the paper will be added here.

## License

Allen Institute Software License (2-clause BSD plus a non-commercial clause).
See [LICENSE](LICENSE). © 2026 Allen Institute.

**Exception:** the files in [`third_party/`](third_party/README.md) are modified copies of code
from the scrattch.mapping and scrattch.bigcat packages, which are licensed under the GNU
General Public License, version 3. They remain under GPL-3: see
[`third_party/LICENSE`](third_party/LICENSE) and, for the origin and changes of each file,
[`third_party/README.md`](third_party/README.md).

## Contact

Dong-Wook Kim — dongwook.kim@alleninstitute.org (ORCID:
[0000-0002-5497-5853](https://orcid.org/0000-0002-5497-5853))

Corresponding authors: Hongkui Zeng (hongkuiz@alleninstitute.org),
David J. Anderson (wuwei@caltech.edu).
