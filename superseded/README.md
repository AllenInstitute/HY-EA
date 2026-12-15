# Superseded scripts

These scripts are from the July 2026 version of this repository. The final revision
replaced them, and they are **not** needed to reproduce the results of the final
manuscript. They are kept for the record only. Each file starts with a `SUPERSEDED` note,
and the folders below mirror where the files used to be (`Matlab/`, `R/`, `R/Source_file/`).
Figure numbers follow the final manuscript.

## Quality control of the behavior snRNA-seq data

| Script | What it did | Replaced by | Why it was replaced |
| --- | --- | --- | --- |
| `R/Behavior_snRNAseq_step_1_pre_QC.R` | Seurat objects and first QC of four 10x Multiome datasets | `R/final_revision/1_data_prep/Step_1_HY_EA_Beh_snRNA-seq_QC_1st_v2.R` | The final revision adds three datasets dated September 2026. |
| `R/Behavior_snRNAseq_step_2_QC.R` | Clustering-based QC and filtering of the cells of step 1 | `R/final_revision/1_data_prep/Step_2_HY_EA_Beh_snRNA-seq_QC_2nd_v2.R` | It filtered the cells of the July step 1; the final QC covers all seven datasets. |

## Activity scores

| Script | What it did | Replaced by | Why it was replaced |
| --- | --- | --- | --- |
| `R/Behavior_snRNAseq_step_4_activity_score.R` | IEG activity scores per cell (July set of scores) | `R/final_revision/4_activity_score/Step_6_AS_benchmarking_v3.R` | The final revision computes seven scores per cell and benchmarks them (`Matlab/AS_v2/AS_benchmark.m`). |
| `R/HY_EA_Rev_Fig_S16_IEG_NN.R` | IEG activity scores of non-neuronal cells (all cells and per ROI) | `R/final_revision/4_activity_score/Step_6_AS_benchmarking_v3.R` with its non-neuronal input lines (37–41 for all ROIs, 43–50 per ROI), which write the non-neuronal `activity_scores_<IEG set>.csv` files from the cell-type tables of `R/HY_EA_Rev_Fig_S16_v3.R`; the scores are tested by `Matlab/final_revision/run_AS_activity_NN.m` | Its scores (`AC_PCA_1st`, `AC_PCA_SCT`) were read only by `HY_EA_Rev_ED_Fig_16.m`. The final analysis reads `activity_scores_<IEG set>.csv` files. |
| `Matlab/HY_EA_Rev_Fig_3_ED_Fig_14_step_1.m` | MATLAB setup (taxonomy, metadata, behavior pairs, reference T-types) and the counts of sex-dominant clusters (Fig. 4a) | `Matlab/final_revision/HY_EA_submission_4_pre_v2.m` | The final setup uses the labels of the 6,000-HVG scVI run. |
| `Matlab/HY_EA_Rev_Fig_3_ED_Fig_14_step_2.m` | Differential activity-score analysis of neurons (supertype and cluster), comparison of F1 scores, DE with adjusted IEG sets | `Matlab/AS_v2/`, run by `Matlab/final_revision/run_AS_activity_v2.m` and `HY_EA_Rev_Fig_S14_v1.m` | It adjusted P values with `fdr_bh`. The final analysis uses its own Benjamini–Hochberg function (`AS_lib.bh`) and the revised cell-level and replicate-level tests. |
| `Matlab/HY_EA_Rev_ED_Fig_15.m` | Dot plots of activity scores for maternal aggression (supertype and cluster) | None (the figure is not in the final manuscript) | It plots the `fdr_bh`-based results of `HY_EA_Rev_Fig_3_ED_Fig_14_step_2.m`. |
| `Matlab/HY_EA_Rev_ED_Fig_16.m` | Differential activity-score analysis of non-neuronal cells (ED Fig. 13a) | `Matlab/AS_v2/`, run by `Matlab/final_revision/run_AS_activity_NN.m` | It adjusted P values with `fdr_bh`. |

## Differential expression between behavioral conditions

| Script | What it did | Replaced by | Why it was replaced |
| --- | --- | --- | --- |
| `R/Behavior_snRNAseq_step_3_DE.R` | Pseudo-bulk DEGs between behavioral conditions with `Libra::run_de` (edgeR, likelihood-ratio test) | `R/final_revision/3_DEG/Step_5_DEG_v2.R` | The final DEGs call edgeR directly (`DGEList`, `filterByExpr`, `calcNormFactors`, `estimateDisp`, `glmFit`/`glmLRT`, `topTags`). |
| `R/HY_EA_Rev_Fig_S17.R` | Filtered the DE tables of the script above at fold change 1.5 | `Matlab/final_revision/HY_EA_Rev_Fig_S17_v3.m` | It read the Libra tables. The final filtering reads the edgeR results directly. |
| `Matlab/HY_EA_Rev_ED_Fig_17.m` | Gene filtering and DEG counts (ED Fig. 14) | `Matlab/final_revision/HY_EA_Rev_Fig_S17_v3.m` | It read the Libra tables. |
| `Matlab/HY_EA_Rev_ED_Fig_19.m` | Fos DE in behavior MERFISH compared with the snRNA-seq DEGs and activity scores (ED Fig. 16c–d) | `Matlab/final_revision/HY_EA_Rev_Fig_S19_v1_short.m` | It used the Libra DEG results and the `fdr_bh`-based activity-score results. |

## Figure scripts replaced in December 2026

These four scripts were in `R/` until the code deposit (December 2026). The first three read the
transferred labels from `pred_df.csv` of an earlier scVI run (HYEA_v4); their replacements use the
labels of the final 6,000-HVG run, saved by Step_4 in `HY_EA.AIT21_all.rda`.

| Script | What it did | Replaced by |
| --- | --- | --- |
| `R/HY_EA_Rev_Fig_S9_scVI_post.R` | Confusion matrices of published annotations vs. transferred labels (ED Figs 7–8) | `R/HY_EA_Rev_Fig_S9_10_v1.R` |
| `R/HY_EA_Rev_Fig_S8.R` | Subclass composition of CCF structures and comparison with external datasets (Suppl. Fig. 2) | `R/HY_EA_Rev_Fig_S8_v3.R` |
| `R/HY_EA_Rev_Fig_S22.R` | River plots of published sexually dimorphic cell types (ED Fig. 18a–c) | `R/HY_EA_Rev_Fig_S22_v2.R` |
| `R/HY_EA_Rev_Fig_S16_MERFISH.R` | Non-neuronal clusters on MERFISH sections (ED Fig. 13b–e) | `R/HY_EA_Rev_Fig_S16_v3.R`, which also writes the non-neuronal cell-type tables and metadata for ED Fig. 13a |

## Quality control of transferred labels

| Script | What it did | Replaced by | Why it was replaced |
| --- | --- | --- | --- |
| `R/Source_file/cal_knn_avg_zscore_dist2cl_centroid_util_DW.R` | Distance of each cell to the centroid of its label, averaged over its nearest neighbors | `R/final_revision/2_label_transfer_QC/cal_knn_avg_zscore_dist2cl_centroid_util_new.R` | It found the nearest neighbors with `RANN::nn2`. The final version uses HNSW search (`BiocNeighbors::findKNN` with `HnswParam`). |
| `R/HY_EA_Rev_Fig_S7.R` | Mapping-quality plots for ED Fig. 6b–c: genes per cell, RF probability and the kNN-averaged z-scored distance per dataset | `R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R` (z-scores) | It computed the z-scores with `RANN::nn2` (the helper above) on all datasets pooled. The final z-scores are computed for each query dataset with HNSW search. |

## RANN in files that were not moved

- `R/final_revision/1_data_prep/umap_pipeline.R`: `transfer_labels_knn()` finds the k
  exact nearest neighbours (default 19) with `RANN::nn2` for a majority-vote label
  transfer in scVI space (the R equivalent of scikit-learn's `KNeighborsClassifier`). It
  is not the kNN averaging of the mapping-quality z-scores, which uses HNSW search.
- `third_party/scrattch.bigcat/reduceDimension_plot.R` (was `R/Source_file/`): `clean_outliers()` calls `nn2()`, but no script
  calls `clean_outliers()`. The function is marked as unused in the file.
- `third_party/scrattch.mapping/scVI_capsule/HANN_utils.R` and `map_knn_cloud.R` (Code Ocean
  capsule files, moved from `scVI_integration_and_label_transfer/`): `get_knn()` has an optional `method = "RANN"` branch. No script uses
  it; the default, `method = "cor"`, searches with Annoy.

## Earlier scVI scripts that were not moved

The Code Ocean capsule mirror `scVI_integration_and_label_transfer/` keeps three earlier
scVI scripts. Each now starts with a note. None of them trained the model of the final
manuscript (see the note at the top of that folder's README):

- `run_scVI.py`: input `/data/HYEA_v4/HYEA.h5ad`, batch key `batch`.
- `run_scVI_pt2.py` and `run_scVI_hyperparameter_tuning.py`: HEAD reference (and query)
  data, 2,000 HVGs, no batch key.
