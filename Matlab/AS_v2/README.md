# AS_v2: IEG activity scores of the HY_EA behavior snRNA-seq data (cell_original and animal_ttest)

This folder holds the MATLAB code for the IEG activity scores (AS), with two statistical modes: `cell_original` (the previous single-cell rules) and `animal_ttest` (a t-test on the animal means). It is AS_v1 without the `cell_ranksum` mode; see "Changes from AS_v1" at the end.

1. **Scores.** `activity_score.R` computes the activity scores per cell for the IEG gene sets, within each supertype: seven since v3 (`Step_6_AS_benchmarking_v3.R`), six before (the copy in `AS_v1`; see the AS_v1 README). See "Scores" below.
2. **Benchmark.** `AS_benchmark.m` tests all 8 gene sets x 7 scores in both modes, over a grid of thresholds. It compares them with the curated behavior reference table. `AS_benchmark_figures.m` draws the heatmaps.
3. **Differential activity.** `AS_activity.m` tests every cell type (cluster or supertype) x behavior contrast, for one score and one mode, for every gene set. It writes p/FDR, effect-size and call matrices. `AS_activity_plot.m` draws dot plots, heatmaps and counts.
4. **Comparisons.** `AS_activity_compare.m` compares a set of `AS_activity` results test by test, for example cell_original vs animal_ttest. `AS_mode_agreement.m` tabulates the agreement of cell_original and animal_ttest for one score across the 8 IEG sets and the Glass's delta thresholds.
5. **Robustness.** `AS_call_support.m` measures how stable the calls of a specification are across nearby gene sets and thresholds. `AS_subsample_support.m` does the same across random subsets of the genes of one gene set (scores from `Step_7_AS_IEG_subsampling.R`). `AS_lopo.m` estimates the performance of the benchmark's choice of specification by nested cross-validation (leave one paradigm, or one reference row, out).

`AS_lib.m` holds the code that the MATLAB scripts share: paths, design, data loading, tests, FDR, the previous rules, and subsampling.

## Folder layout
| path | content |
|---|---|
| `README.md` | this file |
| `AS_lib.m` | shared MATLAB code (static methods, e.g. `AS_lib.design()`) |
| `AS_benchmark.m`, `AS_benchmark_figures.m` | benchmark (script) and its figures |
| `AS_activity.m`, `AS_activity_plot.m` | differential activity and its plots |
| `AS_activity_compare.m` | comparisons of AS_activity results |
| `AS_mode_agreement.m` | cell_original vs animal_ttest agreement per IEG set x threshold (tables for heatmaps) |
| `AS_call_support.m`, `AS_subsample_support.m`, `AS_lopo.m` | robustness of the calls (nearby specifications, random gene subsets); nested cross-validation of the benchmark's choice |
| `results/` | created by the first run: `results/benchmark/<score folder>/<A/P tag>/` and `results/activity/<A/P or ROI tag>/<score>/<run>/` (default output folders) |

## Quick start (MATLAB R2026a)
AS_v1 and AS_v2 use the same function names. Take AS_v1 off the MATLAB path before using AS_v2 (or add AS_v2 last, so it comes first); `which AS_lib` shows which one is used.
```matlab
rmpath(genpath("<...>/Analysis/Activity_score/AS_v1"))   % if AS_v1 is on the path
addpath("<...>/Analysis/Activity_score/AS_v2")

AS_benchmark                                             % full benchmark (settings at the top of the script)
AS_opt = struct('subsample', "fraction"); AS_benchmark   % the same with per-replicate subsampling

R = AS_activity("AS_PCA_F", "cell_original", 0.75);      % Glass's delta > 0.75, clusters, 8 gene sets (+ dot plots)
R = AS_activity("AS_PCA_F", "animal_ttest", 0.75, 'level', "supertype");       % animal means: raw p < 0.05, Glass's delta > 0.75
AS_activity_plot(R, 'type', "heatmap", 'gene_set', "rPRG_T_rPRG_H", 'units', [1638 2299 2375]);

C = AS_activity_compare({R_orig, R_animal}, 'out_dir', "<folder>", 'tag', "noSCT");   % per gene set
```
Default inputs come from `AS_lib.paths()` (taken over from AS_v1 as it was on 2026-10-14):
- scores: `Analysis/Activity_score/supertype_rf_new_v1/activity_scores_<gene set>.csv`;
- metadata: `Analysis/csv/meta_Neuron_scVI.HY_EA_all.csv`;
- supertype list: `Analysis/csv/cell_type_info/st.df.act_rf.csv`;
- taxonomy: `submission_2/Materials/WMB_Taxonomy_AIT21.xlsx`;
- reference table: `submission_4/Figures/scratch/Fig_S13/Beh_ref_info_mat_v5.xlsx` (without the 0554 rows), sheet `Beh_ref_info`; the v4 table (`submission_2/...`) is in a comment line.

A score folder must be used with the metadata release its scores were computed from (the supertype of each cell must match). Results are written under this folder by default (`AS_lib.paths().code_dir`, the folder of `AS_lib.m`).

## Scores
Since `activity_score.R` v3 (`Step_6_AS_benchmarking_v3.R`) the score files `activity_scores_<gene set>.csv` have 7 score columns:

| score | label | IEGs | method | name before v3 |
|---|---|---|---|---|
| `AS_PCA_all` | PCA (all) | all expressed IEGs of the set | PCA, RNA scale.data | same |
| `AS_SCT_PCA_all` | PCA (all_SCT) | all expressed IEGs kept by the SCT model | PCA, SCT residuals | (new) |
| `AS_PCA_F` | PCA (filtered) | JackStraw-filtered IEGs | PCA, RNA scale.data | `AS_noSCT_PCA` |
| `AS_SCT_PCA_F` | PCA (filtered_SCT) | filtered IEGs kept by the SCT model | PCA, SCT residuals | `AS_SCT_PCA` |
| `AS_SCT_sPLS` | sPLS-DA (SCT) | filtered IEGs kept by the SCT model, sparse | sPLS-DA with the condition labels (supervised) | same |
| `AS_AUCell` | AUCell | filtered IEGs kept by the SCT model | ranks of the counts | same |
| `AS_UCell` | UCell | filtered IEGs | ranks of the counts | same |

Score folders from before v3 (6 scores, e.g. `supertype_rf_new_v1` to `v4`, `st_rf_F_xlarge_HVG(_old)`) still work:
- `AS_noSCT_PCA` and `AS_SCT_PCA` are read as `AS_PCA_F` and `AS_SCT_PCA_F`;
- AS_benchmark benchmarks the scores the files have (it prints the ones left out);
- `AS_activity` accepts the old names with a warning; the results go to the folder of the new name (e.g. `AS_SCT_PCA_F/`);
- `AS_SCT_PCA_all` needs v3 score files.

## Statistical modes
| mode | test | effect | threshold (benchmark grid; `AS_activity` 3rd argument) |
|---|---|---|---|
| `cell_original` | previous rules: anova1 + Fisher's LSD + BH within the cell type (PCA/sPLS scores); raw two-sided rank-sum for AUCell/UCell | Glass's delta (control SD) | Glass's delta > t (strict), with q < 0.05; AUCell/UCell: no effect cutoff |
| `animal_ttest` | one-sided pooled t-test on the animal (replicate) means; animals with >= `min_cells_replicate` (5) cells, >= 2 animals per group | Glass's delta on the cells of the animals in the t-test (the animal d is also reported) | Glass's delta > t (strict), with raw p < 0.05 (`animal_alpha` in AS_benchmark; `alpha` in AS_activity, where `p_adjust` "BH" or "BH_within" gives q < alpha; in AS_benchmark, `animal_p_adjust` "BH_within" gives q < `animal_alpha`) |

**Glass's delta:** J · (mean_test − mean_control) / SD_control, from MATLAB's `meanEffectSize(..., Effect = "glass")`. J is the exact small-sample bias correction for the control group, Γ(m/2) / (√(m/2) Γ((m−1)/2)) with m = n_control − 1. J is 0.96 for 20 control cells, 0.97 for 30 and above 0.99 for 100 or more. Glass's delta is unbounded and sensitive to skew and to a small control SD.

**The same settings under different names:**

| AS_activity | AS_benchmark |
|---|---|
| `alpha` | `thr_p_val` (cell_original), `animal_alpha` (animal_ttest) |
| `gene_sets` | `IEG_name` |
| `threshold` | `glass_grid` / `animal_grid` |

| AS_activity output column | `reference_tests_animal_ttest.csv` column |
|---|---|
| `n_test` | `n_test_scored` |
| `nrep_test` | `nA_test` (`nA_test` counts the animals on all cells, `nrep_test` on the cells with a value of the score; they differ only for scores with NA values) |
| `effect` | `effect` (Glass's delta) |
| `d_animal` | `d_animal` |


# Code reference


## Benchmark: `AS_benchmark.m` and `AS_benchmark_figures.m`

### Purpose
This benchmark asks which IEG gene set and which activity score best recover the curated behavior activations of the reference table (`ref_file`, sheet `Beh_ref_info`, effect = 1) without calling the curated non-activations (effect = 0).
- All 8 gene sets x 7 scores (56 combinations; 48 with score files from before v3) are tested in both statistical modes, each over its own grid of thresholds.
- Every combination is scored with TP/FN/FP/TN, F1, MCC, AUROC and bootstrap CIs.
- Figures show each mode at each threshold.

### Usage
```matlab
AS_benchmark                                                    % defaults (Settings section of the script)
AS_opt = struct('subsample', "fraction"); AS_benchmark          % per-replicate subsampling (fraction 0.02)
AS_opt = struct('exclude_ids', ["881370", "886578"]); AS_benchmark      % leave out animals
AS_opt = struct('modes', "animal_ttest", 'animal_grid', [0 0.5 1], 'animal_primary', 0.5); AS_benchmark
AS_opt = struct('as_dir', "<other score folder>"); AS_benchmark  % default out_dir follows as_dir

AS_benchmark_figures(res_dir)                                   % every mode at its primary threshold
AS_benchmark_figures(res_dir, [], [], "all")                    % every threshold of every mode (run by AS_benchmark)
AS_benchmark_figures(res_dir, "animal_ttest", [], 0.5)          % one mode, one threshold
AS_benchmark_figures(res_dir, [], fig_dir, struct('animal_ttest', 0.5, 'cell_original', "all"))
```
- **`AS_opt`.**
  - Its fields must be names of settings, and `AS_opt` is cleared after use.
  - `P`, `D`, `AS_name`, `AS_disp` and `AS_supervised` cannot be overridden.
  - Bad settings are errors before any data is read: an unknown setting or mode name, a primary threshold that is not in its grid, a threshold out of range or NaN (a negative Glass's delta in `glass_grid`, `animal_grid` or `glass_supertype`), `animal_alpha` outside (0, 1], or a bad subsampling setting.
- **`res_dir`.** The results folder, for example `.../results/benchmark/supertype_rf_new_v1/All`.
- **`AS_benchmark_figures` inputs.**
  - `modes`, the field names of a `thr` struct and the thresholds must exist in the results.
  - A numeric `thr` applies to every selected mode.
  - All of these are checked before anything is written. A bad one is an error that lists what is available.

### Settings (defaults)
| setting | default | meaning |
|---|---|---|
| `as_dir`, `meta_file`, `tax_file`, `ref_file`, `st_file` | `AS_lib.paths()` | score files (`activity_scores_<gene set>.csv`), metadata, taxonomy, reference table, supertype list (`""` = all scored supertypes) |
| `out_dir` | `""` | `""` = `<this folder>/results/benchmark/<last folder name of as_dir>` (dots kept, e.g. `scores_v2.1`), resolved after the overrides; results go to `<out_dir>/<Anterior\|Posterior\|All>[_excl_<IDs>][_sub...][_BHwithin[_c...]]` |
| `IEG_name` | `D.gene_sets` (8) | gene sets; the scores are fixed: `D.scores` (7), or the 6 that score files from before v3 have |
| `rep_col`, `type_label` | `"Exp_condition_d"`, `"rf"` | replicate (animal) column; metadata label prefix |
| `exclude_ids`, `exclude_col` | empty, `"external_donor_name"` | animals left out before anything else |
| `ind_AP` | 3 | 1 = anterior (ROI-1/3), 2 = posterior (ROI-2/4), 3 = all |
| `min_replicates` | 2 | animal_ttest needs max(2, `min_replicates`) animals per group |
| `min_cells_replicate` | 5 | cells of the score for an animal to count (animal_ttest) |
| `n_boot`, `fp_counts_down` | 2000, false | bootstrap resamples; whether a DOWN call on an effect = 0 row is also an FP (animal_ttest) |
| `thr_num_cl`, `thr_num_st`, `thr_num_b`, `thr_p_val` | 10, 20, 15, 0.05 | cell_original gates and FDR level |
| `modes` | `["cell_original", "animal_ttest"]` | modes run (any order; the bootstrap CIs do not depend on it) |
| `primary_mode` | `"cell_original"` | the mode summarized in the log; must be a mode name, and if it is not in `modes` the first run mode is used |
| `glass_grid`, `glass_primary`, `glass_supertype` | `[0 0.25 0.5 0.75 1]`, 0.75, 0.5 | cell_original Glass's delta thresholds; fixed threshold for supertype-level reference rows |
| `animal_grid`, `animal_primary`, `animal_alpha` | `[0 0.25 0.5 0.75 1]`, 0.75, 0.05 | animal_ttest Glass's delta thresholds; raw t-test p level, or the BH q level with `animal_p_adjust` "BH_within" (the same for every threshold) |
| `animal_p_adjust`, `animal_bh_contrasts` | `"none"`, `[1 2 4 5 6 8 9]` | animal_ttest p adjustment: "none" (raw p) or "BH_within" (BH per direction within each reference unit over `animal_bh_contrasts`, as AS_activity's `p_adjust` "BH_within" run with these contrasts; an empty list is an error); with "BH_within" (and animal_ttest in `modes`) the output folder gets `_BHwithin`, plus `_c<i-j-...>` when the contrasts are not the default |
| `subsample`, `subsample_value`, `subsample_min`, `subsample_draws`, `subsample_seed` | `"none"`, NaN, 5, 10, 1 | per-replicate subsampling (see below) |

### Cells, units and reference rows
- **Cells.** The scored cells of the supertypes in `st_file` whose supertype in the score file matches the metadata.
  - The cells of excluded animals, and of the other A/P half, are removed first.
  - So both modes and every count use the same cells.
- **Units.** Clusters (cluster id from the metadata) and supertypes (from the score file).
- **Reference rows.** A row lists clusters (`cl:<id>`), or only a supertype (`st:<label>`) when the cluster field is empty or NA.
  - Rows are checked for unknown contrasts or clusters, and for effects other than 0/1.
  - Clusters that belong to another supertype give a warning and are kept as listed.
  - Duplicate or contradictory rows (same contrast and unit) produce a warning.
- **Contrasts.** The nine contrasts, test vs control:

  | # | contrast |
  |---|---|
  | 1 | Attack-M vs. Control-M |
  | 2 | Sexual-M vs. Control-M |
  | 3 | Sexual-M vs. Attack-M |
  | 4 | Sexual-F vs. Control-F |
  | 5 | Predator Fear vs. Control-Fear |
  | 6 | Fasting vs. Control-Feeding |
  | 7 | Fasting + Re-fed vs. Control-Feeding |
  | 8 | Fasting + Re-fed vs. Fasting |
  | 9 | Attack-Mom vs. Control-Mom |

### Statistics per mode

**cell_original (previous rules)**
- **PCA and sPLS-DA scores.**
  - Unit gate for a cluster: > `thr_num_cl` cells, cells in >= 2 conditions, and one condition with >= `thr_num_cl` cells.
  - Unit gate for a supertype: > `thr_num_st` cells and >= 2 conditions.
  - Test: `anova1` over the conditions present, then LSD `multcompare`, then BH over all condition pairs of the unit.
  - A contrast is called when all of these hold (strict inequalities):
    - BH q < `thr_p_val`;
    - both groups have > `thr_num_b` cells;
    - Glass's delta (test - control mean, in control SD) is > t (UP) or < -t (DOWN).
  - Supertype-level reference rows use `glass_supertype` at every grid value.
- **AUCell and UCell.**
  - Test: a raw two-sided rank-sum p < `thr_p_val`. There is no test when both means are 0. The direction comes from the means.
  - There is no effect-size cutoff, so the calls are the same at every grid value.
  - Clusters are gated as above; supertypes are not gated.
- **Outcomes.**
  - Rows are never NT.
  - For effect = 1 rows, a TP needs an UP call (AUCell/UCell: UP or DOWN).
  - For effect = 0 rows, an UP or DOWN call is an FP.
- This mode reports no AUROC and no row statistic.

**animal_ttest**
- **Which tests.** Computed only for the reference unit x contrast tests (raw p needs no family). With `animal_p_adjust` "BH_within", the reference units are also tested in every `animal_bh_contrasts` contrast, which form their BH family.
- **Animal means.** For each score, take the mean over each animal's cells in the unit. Only animals with >= `min_cells_replicate` cells with a value count.
- **When a test is run.** When both groups have >= max(2, `min_replicates`) such animals.
- **Test.** A one-sided pooled two-sample t-test, as `ttest2`, giving `p_up` and `p_down`.
- **Effect.** Glass's delta on the cells of the animals that enter the t-test, the same effect as cell_original. Also md = difference of the group means of the animal means, and the animal d = md / pooled SD (`d_animal`).
- **Calls.** No FDR is applied (the default, `animal_p_adjust` "none").
  - UP: `p_up` < `animal_alpha`, md > 0 and Glass's delta > t.
  - DOWN: `p_down` < `animal_alpha`, md < 0 and Glass's delta < -t.
  - With `animal_p_adjust` "BH_within": `p_up` and `p_down` are BH-adjusted separately, per unit and score, over the unit's testable `animal_bh_contrasts` contrasts (a reference contrast outside them stays unadjusted), and q replaces p in the rules above. `reference_tests_animal_ttest.csv` gives the adjusted `q_up` (equal to `p_up` without adjustment).
  - At t = 0 this is the raw-p rule alone, apart from the rare test where the t-test and Glass's delta disagree in sign.
- **Row testability.** From the all-cell counts, both groups need >= max(2, `min_replicates`) animals with >= `min_cells_replicate` cells.
- **Row statistic.** The maximum Glass's delta.

### Calls, outcomes and metrics
- **Row call.** UP if any tested unit of the row is UP, else DOWN if any is DOWN, else NS.
- **NT.** For animal_ttest, a row is NT when no listed unit is testable from the counts of all cells (cell_original rows are never NT).
- **NA ("not scored").** A row that is testable but where no unit has values of the score.
  - NA counts as not detected (FN or TN).
  - Its row statistic is -Inf.
  - It is counted in `n_not_scored`.
- **Outcome.**
  - For effect = 1 rows: TP if UP, else FN.
  - For effect = 0 rows: FP if UP (or DOWN when `fp_counts_down`), else TN.
- **Evaluable rows.** The rows that are not NT for any of the gene set x score combinations of the mode.
  - The other rows are excluded for all combinations, and listed in `excluded_rows.csv` with the reason.
  - A row that is testable for only some gene sets is excluded too, with a warning.
- **Metrics.**
  - Precision, recall, specificity and BA.
  - F1 = 2TP / (2TP + FP + FN), and 0 when TP = 0. MCC is 0 when undefined.
  - AUROC: of the row statistic, effect 1 vs 0, with ties counted as 1/2. Not computed for cell_original.
  - `baseline_F1`: the F1 of calling every row UP.
- **Bootstrap CIs.**
  - `n_boot` resamples of the evaluable rows, drawn within effect = 1 and effect = 0, and paired across combinations.
  - The random stream is reset (`rng(1, 'twister')`) before each mode x threshold. So the CIs depend only on that mode's evaluable rows and calls, not on the order of `modes` or the position of the threshold in its grid; modes and thresholds with the same evaluable rows use the same resamples.
  - CIs are the 2.5 and 97.5 percentiles (`F1_lo`/`F1_hi`, `AUROC_lo`/`AUROC_hi`).
- **best.** The unsupervised combination with the highest F1; ties are broken by MCC, then AUROC.
  - AS_SCT_sPLS is supervised by the condition labels, so it is reported but never best.
- **tied_with_best.** True for unsupervised combinations where the 2.5 percentile of the paired bootstrap difference F1(best) - F1(combination) is <= 0.

### Subsampling
- **Rules.** `subsample` is `"fraction"`, `"median"` or `"quantile"`. The default `subsample_value` is 0.02, 1 or 0.5 respectively.
- **Target number of cells per replicate, in every unit.**
  - `"fraction"`: ceil(value x the unit's cells).
  - `"median"`: ceil(value x the median cells per replicate).
  - `"quantile"`: ceil(that quantile of the cells per replicate).
  - The target is never below `subsample_min`.
- **Cutting.** A replicate with more cells than the target keeps a random subset of that many cells.
- **Draws.** There are `subsample_draws` draws.
  - Each unit has its own random stream, seeded from `subsample_seed` and the unit key (`cl:<id>` / `st:<label>`). So the draws are the same as in AS_activity.
  - Every draw is tested as without subsampling, in both modes.
- **Combining the draws.**
  - Calls: kept when made in more than half of the draws.
  - Testability flags: majority over the draws.
  - Counts, p, q and effect sizes: medians over the draws.
- **Folder suffix.** For example `_subfrac0.02`. `-min<n>`, `-d<n>` and `-seed<n>` are added for non-default settings.

### Outputs (`<out_dir>/<A/P tag><sub tag>[_BHwithin[_c...]]/`)
| file | content / columns |
|---|---|
| `metrics.csv` | mode, gene_set, score, score_label, supervised, threshold, primary, n_rows (evaluable), TP, FP, FN, TN, NT (excluded rows), precision, recall, specificity, F1, F1_lo, F1_hi, MCC, BA, AUROC, AUROC_lo, AUROC_hi, baseline_F1, best, tied_with_best, n_DOWN_eff0, n_DOWN_eff1, n_not_scored, rule |
| `metrics_by_paradigm.csv` | mode, gene_set, score, paradigm, n_rows, TP, FN, FP, TN, NT (primary threshold, evaluable rows) |
| `calls_<mode>.csv` | mode, gene_set, score, threshold, ref_row, ref_no, contrast, supertype, clusters, effect, call (UP/DOWN/NS/NA/NT), outcome (TP/FN/FP/TN/NT), row_stat, rule |
| `reference_tests_animal_ttest.csv` | one row per reference row x unit x gene set x score: gene_set, score, ref_row, ref_no, unit, contrast, n_test, n_ctrl, n_test_scored, n_ctrl_scored, nA_test, nA_ctrl (animals with >= `min_cells_replicate` cells), testable, scored, p_up, q_up (BH_within q; = p_up with `animal_p_adjust` "none"), effect (Glass's delta), d_animal, row_stat (Glass's delta), frac_draws_up (share of draws UP at `animal_primary`) |
| `excluded_rows.csv` | mode, ref_row, ref_no, contrast, supertype, clusters, effect, reason |
| `coverage.csv` | gene_set, n_cells_file, n_excluded_animals_cells, n_not_in_meta (includes cells of the other A/P half), n_supertype_mismatch, n_used, n_meta_cells_scored_supertypes, n_supertypes, n_replicates_without_cells, frac_scored_<score> (share of the metadata cells of the scored supertypes that have a value), and with subsampling frac_kept_subsample_cluster / _supertype |
| `excluded_animals.csv` | <exclude_col>, condition, n_cells (with `exclude_ids`) |
| `subsample_targets.csv` | gene_set, unit, unit_type, n_cells, n_replicates, max_cells_replicate, target, n_kept (draw 1) (with subsampling) |
| `AS_benchmark_results.mat` | ref, metrics, by_paradigm, calls, coverage, ref_tests, excluded, excluded_animals, settings, IEG_name, AS_name, pair_label, sub_tab |

**`threshold` and `rule`.**
- `threshold` holds Glass's delta.
- `rule` describes it, for example "Glass's delta > 0.75 (previous rules)" or "raw p < 0.05, Glass's delta > 0.75".

**Figures and tables (`AS_benchmark_figures`).** `<sfx>` is `_thr<value>` for every threshold, the primary one included, e.g. `_thr0.75`.

| file | content |
|---|---|
| `AS_benchmark_heatmap_<mode><sfx>.png/.pdf` | F1 (with TP/FN/FP/TN) and AUROC per gene set x score; white = all-UP baseline (F1) or 0.5 (AUROC); box = best; bold = best or tied with best; supervised column grey |
| `AS_benchmark_by_score_<mode>.png/.pdf` | one panel per score: F1 per gene set x threshold (columns; bold = primary); the axis label is the rule with the threshold written as t |
| `AS_benchmark_reference_<mode><sfx>.png/.pdf` | outcome per reference case (activations first) x score/gene set; blue = correct, orange = error, dark = UP called; grey = NA/NT; right margin = unsupervised combinations called UP |
| `reference_matrix_<mode><sfx>.csv` | ref_row, ref_no, contrast, supertype, clusters, effect, then one column `<score>__<gene set>` with the outcome (NA where the score was not computed) |
| `reference_summary_<mode><sfx>.csv` | the same row columns, then n_UP_<score>, n_UP_unsupervised, n_combinations_unsupervised |

**Figure titles.** Each title has three lines:
1. The mode ("cell original", "animal t-test"), the rule and the number of reference cases.
2. The cells (A/P half) and the subsampling settings.
3. The legend.

### Notes
- **Equivalence with AS_v1** (same settings; since 2026-10-17 the `score` and `score_label` columns use the v3 names, e.g. `AS_PCA_F` for AS_v1's `AS_noSCT_PCA`): the calls, outcomes, point metrics (TP/FP/FN/TN, precision, recall, F1, MCC, BA, AUROC, best), coverage, excluded rows and `reference_tests_animal_ttest.csv` are identical to those of AS_v1 (since 2026-10-26 the last has the extra column `q_up`, equal to `p_up` with `animal_p_adjust` "none"). Only the bootstrap CIs (`F1_lo`/`F1_hi`, `AUROC_lo`/`AUROC_hi`) and `tied_with_best` differ, because of the new seeding.
- **Defaults** now match the AS_activity defaults: `min_cells_replicate` 5, `thr_num_st` 20, `thr_num_b` 15 (AS_v1: 3, 10, 10). Use `AS_opt = struct('min_cells_replicate', 3, 'thr_num_st', 10, 'thr_num_b', 10)` for the AS_v1 defaults.


## AS_activity and AS_activity_plot: differential activity scores per cell type

`AS_activity` tests every cell type (cluster or supertype) x behavior contrast for one activity score, one test mode (cell_original or animal_ttest) and one level, for all eight IEG gene sets (or a chosen subset). It writes p-value or FDR, effect-size and call matrices and plots. `AS_activity_plot` draws dot plots, heatmaps and a count overview of these results. The statistics are those of `AS_benchmark.m` for the same mode and threshold.

### Usage
```matlab
R = AS_activity("AS_PCA_F", "cell_original");                     % Glass's delta > 0.75, clusters, 8 gene sets
R = AS_activity("AS_PCA_all", "cell_original", 0.5, 'level', "supertype");     % the previous supertype rule
R = AS_activity("AS_PCA_F", "animal_ttest", 0.75);                 % animal means: raw one-sided p < 0.05, Glass's delta > 0.75
R = AS_activity("AS_PCA_F", "animal_ttest", 0.75, 'alpha', 0.01);               % raw p < 0.01
R = AS_activity("AS_PCA_F", "animal_ttest", 0, 'p_adjust', "BH");               % FDR < 0.05, no effect-size cutoff
R = AS_activity("AS_PCA_all", "animal_ttest", 1, 'p_adjust', "BH_within", 'contrasts', [1 2 4 5 6 8 9]);  % BH within each cell type over these 7 contrasts
R = AS_activity("AS_PCA_F", "animal_ttest", 0.75, 'subsample', "fraction", 'plot', "both");
R = AS_activity("AS_PCA_all", "cell_original", 0.5, 'gene_sets', "rPRG_T_rPRG_H_dPRG_T", 'level', "supertype");
R = AS_activity("AS_PCA_F", "cell_original", [], 'contrasts', [1 2], 'save', false, 'plot', "none");

AS_activity_plot(R, 'type', "heatmap", 'gene_set', "rPRG_T_rPRG_H", 'units', [1638 2299 2375]);
AS_activity_plot(folder, 'units', "0565 VMH Fezf1 Glut_3", 'file', "VMH");   % all clusters of a supertype
AS_activity_plot(folder, 'type', "dotplot", 'file', "figs/*_dot");            % figs/<gene set>_dot.png/.pdf
AS_activity_plot(fullfile(folder, "all_results.csv"), 'type', "counts", 'contrasts', ["Attack-M vs Control-M", "Sexual-F vs. Control-F"]);
```

### Arguments and options of AS_activity
| name | default | meaning |
|---|---|---|
| `AS_name` | (required) | score column: AS_PCA_all, AS_SCT_PCA_all, AS_PCA_F, AS_SCT_PCA_F, AS_SCT_sPLS, AS_AUCell, AS_UCell (the names before v3, AS_noSCT_PCA and AS_SCT_PCA, are accepted with a warning) |
| `mode` | (required) | `cell_original` or `animal_ttest` (see Statistics) |
| `threshold` | `[]` = 0.75 | Glass's delta cutoff >= 0. cell_original: not used for AUCell/UCell. animal_ttest: a value in (0, 0.1] gives a warning, since it looks like an old p level (set the p level with `alpha`) |
| `gene_sets` | all 8 | gene sets (`activity_scores_<gene set>.csv` in `as_dir`) |
| `level` | "cluster" | "cluster" or "supertype" |
| `alpha` | 0.05 | significance level of the calls: the FDR level, or the raw p with `p_adjust` "none" (the animal_ttest default). AS_benchmark's `thr_p_val` (cell_original) and `animal_alpha` (animal_ttest) |
| `p_adjust` | "" | "" = mode default ("BH" for cell_original, "none" for animal_ttest); "BH", "BH_within" or "none". For animal_ttest, "BH" is over all cell types x `family_pairs` and "BH_within" within each cell type over `contrasts`; for cell_original, whose BH is within the cell type already, "BH_within" is the same as "BH" (settings record "BH") |
| `contrasts` | 1:9 | indices, or labels ("Attack-M vs. Control-M"; "vs" also accepted) |
| `family_pairs` | [1 2 4 5 6 7 8 9] | contrasts that form one BH family (animal_ttest with `p_adjust` "BH") |
| `min_replicates`, `min_cells_replicate` | 2, 5 | testability rules of animal_ttest (see Statistics) |
| `thr_num_cl`, `thr_num_st`, `thr_num_b` | 10, 20, 15 | cell-number gates of cell_original |
| `subsample`, `subsample_value`, `subsample_min`, `subsample_draws`, `subsample_seed` | "none", NaN, 5, 10, 1 | per-animal subsampling ("fraction" 0.02, "median" 1, "quantile" 0.5 as defaults of the value) |
| `exclude_ids`, `exclude_col`, `ind_AP` | none, "external_donor_name", 3 | animals to leave out (values of `exclude_col`); A/P half (1 anterior, 2 posterior, 3 all) |
| `roi_d` | [] | ROIs to keep: the numbers k of the metadata's `roi_d` "ROI-k", e.g. 2 or [1 3]; [] = all. Not together with `ind_AP` (anterior = [1 3], posterior = [2 4]). One run per ROI: `for k = 1:4, AS_activity(..., 'roi_d', k); end` |
| `rep_col`, `type_label` | "Exp_condition_d", "rf" | animal (replicate) column; metadata label prefix of the cell types |
| `as_dir`, `meta_file`, `tax_file`, `st_file` | `AS_lib.paths()` | inputs; `st_file` = "" uses every supertype in the score files |
| `out_dir` | `<this folder>/results/activity` | root of the result folders |
| `save` | true | write the files |
| `plot` | "dotplot" | "dotplot", "heatmap", "both" or "none"; the count overview is always added. Saved in `plots/` with `save`, shown on screen without it |
| `plot_units`, `plot_contrasts`, `max_units` | [], [], 80 | cell types / contrasts of the plots (passed to AS_activity_plot) |

### Statistics
**Cells and cell types.** Cells are those of the score file that:
- belong to the supertypes listed in `st_file`;
- are in the metadata with the same supertype;
- are not from animals left out with `exclude_ids`;
- are in the chosen A/P half, or in the chosen ROIs (`roi_d`). The tests then use only these cells: in cell_original the cells of a cell type in those ROIs, in animal_ttest the animal means over them. A condition with fewer than `min_replicates` animals (at least 2) in the chosen ROIs, including none, gives a warning; in animal_ttest its tests are then NT, as usual. The label and the plot titles name the ROIs (e.g. "... | cluster | ROI-2"), so AS_activity_compare tells per-ROI results apart.

Cells whose score is NA are left out of every test (the metadata is read with `AS_lib.load_meta`).
- Clusters come from the metadata (`rf_AIT21_cluster_id`) and are labeled from the taxonomy.
- Supertypes come from the score file.
- The 9 contrasts compare test vs control:
  1. Attack-M vs. Control-M
  2. Sexual-M vs. Control-M
  3. Sexual-M vs. Attack-M
  4. Sexual-F vs. Control-F
  5. Predator Fear vs. Control-Fear
  6. Fasting vs. Control-Feeding
  7. Fasting + Re-fed vs. Control-Feeding
  8. Fasting + Re-fed vs. Fasting
  9. Attack-Mom vs. Control-Mom

**cell_original (the previous rules).**
- **Gate per cell type** (cells with a score value):
  - cluster: more than `thr_num_cl` cells, at least 2 conditions with cells, and at least `thr_num_cl` cells in the largest condition;
  - supertype: more than `thr_num_st` cells and at least 2 conditions.
- **PCA/sPLS scores:**
  - one-way ANOVA over all conditions present in the cell type, then Fisher's LSD comparisons of all pairs (`multcompare`), with BH over all pairs of that cell type;
  - a contrast is tested when both conditions have more than `thr_num_b` cells;
  - UP when q < alpha and Glass's delta > threshold; DOWN when q < alpha and Glass's delta < -threshold (strict inequalities);
  - with `p_adjust` "none", the raw LSD p < alpha is used and q is NaN.
- **Glass's delta** = J (mean_test - mean_control) / SD_control, i.e. `meanEffectSize(xc, xt, Effect="glass")` with the sign flipped. J is MATLAB's small-sample correction for the control group (see Statistical modes; 0.84 for 6 control cells, 0.97 for 30). It is +/-Inf when SD_control = 0. animal_ttest uses the same function.
- **AUCell/UCell:**
  - only the cluster gate applies; a contrast is tested when both conditions have cells;
  - two-sided `ranksum` p < alpha, direction from the means, no effect-size cutoff, no FDR (q = NaN);
  - when both means are 0, no test is run and the call is NS. `threshold` is not used (a message says so; the folder still carries the `glass<thr>` tag).
- `nrep_*` is NaN.

**animal_ttest.**
- **Animal means:** for each cell type x contrast, the mean score per animal (`rep_col`), using only animals with >= `min_cells_replicate` cells with a score value.
- **Testable:** both groups have >= max(2, `min_replicates`) such animals.
- **Test:** one-sided pooled two-sample t-tests in each direction (the formula of `ttest2`, computed by `AS_lib.animal_ttest`, the same function AS_benchmark uses). t = (m_t - m_c) / sqrt(s^2 (1/n_t + 1/n_c)), with s^2 = ((n_t - 1) var_t + (n_c - 1) var_c) / (n_t + n_c - 2) and df = n_t + n_c - 2.
- **Effect:** Glass's delta on the cells of the animals that enter the t-test (those with >= `min_cells_replicate` cells), computed as in cell_original. The animal d = (m_t - m_c) / s (NaN when s = 0) is reported as `d_animal`.
- **Call (raw p, the default):** UP when p_up < alpha, m_t > m_c and Glass's delta > threshold. DOWN when p_down < alpha, m_t < m_c and Glass's delta < -threshold.
- **With `p_adjust` "BH":** applied per direction over all testable cell types x contrasts of a gene set, separately for each gene set and level. The `family_pairs` contrasts form one family; it is always computed in full, so q does not depend on `contrasts`. Every other requested contrast (by default 3, Sexual-M vs. Attack-M) is a family of its own. q < alpha replaces p < alpha.
- **With `p_adjust` "BH_within":** applied per direction within each cell type, over its testable contrasts among `contrasts` (`family_pairs` is not used), separately for each gene set and level, like the cell_original BH within the cell type. q therefore depends on `contrasts`: run with `'contrasts', [1 2 4 5 6 8 9]` for the 7 contrasts of the benchmark and Extended Data Fig. 14a. A cell type testable in only one contrast gets q = p. q < alpha replaces p < alpha.
- `p` and `q` are those of the direction of the animal-mean difference. `nrep_*` is the number of animals used.

**Subsampling** (`subsample` other than "none").
- **Target per cell type:** t = ceil(value x the cell type's cells) for "fraction", ceil(value x the median cells per animal) for "median", or ceil(that quantile of the cells per animal) for "quantile". The target is never below `subsample_min`.
- **Draws:** every animal with more than t cells keeps a random t of them. The random stream of each cell type is seeded from `subsample_seed` and the key "cl:<id>" or "st:<label>", so the draws are the same as in AS_benchmark. Each of the `subsample_draws` draws is tested as without subsampling.
- **Call:** the call made in more than half of the draws; NT when more than half are NT, else NS.
- **Reported values:** effect, p, q and the counts are medians over the draws (NaN ignored). `stability` is the share of draws that made the final call, and `sub_target` = t.
- With animal_ttest, a warning is given when `subsample_min` < `min_cells_replicate` (animals cut below `min_cells_replicate` cells drop out of the t-tests).

### Outputs
**R** (table, one row per gene set x cell type x contrast, ordered by gene set (in the order given), then cell type (clusters by id, supertypes by label), then contrast):

| column | content |
|---|---|
| `gene_set`, `unit`, `cluster_id`, `unit_label`, `supertype` | cell type: unit = cluster id as text or supertype label; cluster_id NaN at supertype level |
| `contrast_i`, `contrast` | contrast index and label |
| `n_test`, `n_ctrl` | cells with a score value in the test / control condition |
| `nrep_test`, `nrep_ctrl` | animal_ttest: animals with >= `min_cells_replicate` cells (NaN in cell_original) |
| `effect` | Glass's delta; > 0 = higher in the test condition |
| `d_animal` | animal_ttest: animal d = animal-mean difference / pooled SD of the animal means (NaN in cell_original) |
| `p`, `q` | p of the call's direction (cell_original: LSD p, or two-sided rank-sum p for AUCell/UCell); BH q (NaN with p_adjust "none" and for cell_original rank scores) |
| `call`, `significant` | UP / DOWN / NS / NT; call is UP or DOWN |
| `stability`, `sub_target` | share of draws with this call (1 without subsampling); per-animal target (NaN without) |

**`R.Properties.UserData`** (also saved as `settings.json`) holds:
- AS_name, mode, level, threshold;
- effect_cutoff (the threshold, or 0 for cell_original rank scores), alpha (the significance level of the calls), p_adjust;
- effect_type ("Glass's delta") and effect_file (glass_delta);
- stat ("FDR" or "p") and stat_desc (a description of the test);
- rule (e.g. "q < 0.05, Glass's delta > 0.75", or "raw p < 0.05, Glass's delta > 0.75" for animal_ttest);
- label (e.g. "AS_PCA_F | cell_original | Glass's delta > 0.75 | cluster", plus the ROIs with `roi_d` and the settings tags of the folder when there are any; the gene-set tag is not part of it);
- gene_sets, contrasts, contrast_labels, family_pairs, the minimum-count and thr_num settings;
- subsample (rule, value, min, draws, seed, label, tag);
- exclude_ids, exclude_col, ind_AP, roi_d (the ROIs used, sorted), AP (the cell tag of the folder: All, Anterior, Posterior or ROI-k, e.g. ROI-2 or ROI-1+3, plus `_excl_<ids>` with exclude_ids), rep_col, type_label;
- input paths, folder ("" without `save`) and date.

**Folder** (with `save`): `<out_dir>/<All|Anterior|Posterior|ROI-k>[_excl_<ids>]/<AS_name>/<mode>_<level>_<thr tag><tags>/`.

The thr tag is `glass<thr>`. Tags are added, in this order, for settings that differ from fixed reference values. These are the constants AS_v1's folder tags used, not the option defaults, so folder names are the same as in AS_v1:
- `_alpha<a>` (alpha other than 0.05); `_rawp` (cell_original with `p_adjust` "none"); `_BH` (animal_ttest with `p_adjust` "BH"); `_BHwithin` (animal_ttest with `p_adjust` "BH_within");
- `_c<i-j-...>`, `_fam<...>`;
- `_minrep<n>` (reference 2), `_mincellrep<n>` (3), `_numcl<n>` (10), `_numst<n>` (10), `_numb<n>` (10). With the current defaults, every run therefore carries `_mincellrep5_numst20_numb15`;
- `_rep-<col>`, `_<type_label>`;
- `_allst` or `_st-<file>`;
- `_as-<score folder>` (the folder name, compared with that of the default `as_dir`; a trailing separator is ignored);
- the subsampling tag, e.g. `_subfrac0.02` (with `-min<n>`, `-d<n>`, `-seed<n>`);
- last, `_gs-<gene sets>` when the gene sets are not the 8 default ones: the names in the default order (other gene sets after them), joined by `+`, e.g. `_gs-rPRG_T+IEG_Kim`. The same gene sets given in another order use the same folder.

Examples: `cell_original_supertype_glass0.5_alpha0.1_rawp_c1-2_mincellrep5_numst20_numb15_allst_gs-rPRG_T`, `animal_ttest_cluster_glass0.75_alpha0.01_BH_mincellrep5_numst20_numb15`.

Folder contents:
- `all_results.csv` (R) and `settings.json`;
- `FDR.csv` / `FDR_sig.csv` (when stat = FDR) or `pvalue.csv` / `pvalue_sig.csv`;
- `<effect_file>.csv` / `<effect_file>_sig.csv`, and `call.csv`; animal_ttest also writes `animal_d.csv` / `animal_d_sig.csv`.

  These are wide files: columns gene_set, unit, cluster_id, unit_label, supertype, then one column per requested contrast, headed by the contrast label. The `_sig` files are NaN wherever the call is not UP or DOWN; the files without `_sig` hold the unmasked values.
- `summary_counts.csv`: gene_set, contrast_i, contrast, n_UP, n_DOWN, n_NS, n_NT;
- `plots/`: `<gene_set>_dotplot` and/or `<gene_set>_heatmap` .png/.pdf, plus `overview_counts.png/.pdf`. They are written by AS_activity_plot (`file` = `plots/*_<type>` and `plots/overview_counts`).

### AS_activity_plot options
- `type`: "dotplot" (default), "heatmap" or "counts".
- `gene_set`: "" draws one figure per gene set.
- `units`: [] picks the cell types with significant calls (most calls first, then the smallest q or p; at most `max_units`, 80; clusters sorted by id). It also accepts cluster ids, cluster labels, unit keys, or supertype labels (all of the supertype's clusters). At supertype level give supertype labels.
- `contrasts`: indices or labels.
- `clim`: largest |effect| of the colour scale. Default: the 95th percentile of the significant |effects| shown, at least 2x the cutoff.
- `max_q_log`: 10.
- `label`: "label" or "id".
- `show_values`: true.
- `file`: "" = no files; otherwise `<file>_<gene_set>.png/.pdf`, or `<file>.png/.pdf` for counts (a .png/.pdf extension in `file` is dropped). A `*` in `file` is replaced by the gene set instead (by "counts" for the count overview), e.g. `plots/*_dotplot` gives `plots/<gene_set>_dotplot.png`.
- `show`: [] = on screen only when not saving. Saved figures that are not shown are closed unless the handles are requested.
- `title`: "" = default title (gene set, score, mode as "cell original" / "animal t-test", level, rule; plus the subsampling).
- It returns the figure handles (Tag = gene set, or "counts").

Figure design:
- **Heatmap:** significant effects in a diverging colour map that is neutral inside the cutoff and runs from 25 to 100% of red (UP) or blue (DOWN) beyond it. n.s. is grey; not testable is white with "nt". Values are printed (+/-Inf when the control SD is 0).
- **Dot plot:** significant tests only. Colour = effect; dot size = -log10 FDR (or -log10 p when there is no FDR), from the significance level up to `max_q_log`, with a size legend.
- **Counts:** two heatmaps (UP, DOWN) of the number of cell types with significant calls per gene set x contrast. "(n)" is the number of cell types testable in any of the shown contrasts.

### Notes
- **Differences from AS_benchmark** (otherwise the statistics are the same for the same mode and threshold):
  - cell_original at supertype level uses `threshold`; AS_benchmark uses `glass_supertype` (0.5) for supertype-level reference rows at every grid value (previous rules).
- **Equivalence with AS_v1** (same settings): every output of both modes is identical to AS_v1 (tables, CSV files, plots and folder names), apart from folder and date. Since 2026-10-17 `AS_noSCT_PCA` and `AS_SCT_PCA` are called `AS_PCA_F` and `AS_SCT_PCA_F`, so their results go to `<AS_name>` folders of those names. Two exceptions: `R.Properties.UserData` / `settings.json` no longer have `min_cells`; and for animal_ttest with `p_adjust` "BH", `stat_desc` now names the BH families correctly, so it differs, and so does the plot subtitle that prints it.
- **`min_cells`** is no longer an option. Passing it is an error. Otherwise MATLAB would match it to `min_cells_replicate`, because it accepts any unambiguous prefix of an option name.
- **Overwriting:** a saved run replaces the files of its folder, including the plots of an earlier run in `plots/` (the `*_dotplot`, `*_heatmap` and `overview_counts` files are deleted first, also with `plot` "none"; other files there are kept). Runs on different gene sets never share a folder (see the `_gs-` tag), so a quick run on one gene set does not replace the results of all 8.
- **Running time:** each call reads the metadata once (about 10-30 s), plus about 5-10 s per gene set. cell_original with subsampling is the slowest (ANOVA per cell type and draw).


## AS_activity_compare: agreement between differential activity results

`AS_activity_compare` compares a set of `AS_activity` results test by test. A typical question: how often does the single-cell test (cell_original) give the same call as the animal-level t-test for the same cell type and behavior contrast? It can also compare scores, thresholds or gene sets with each other.

### Usage
```matlab
R1 = AS_activity("AS_PCA_F", "cell_original", 0.75);              % all 8 gene sets, clusters
R2 = AS_activity("AS_PCA_F", "animal_ttest", 0.75);
C  = AS_activity_compare({R1, R2});                                 % per gene set: R1 vs R2
C  = AS_activity_compare({R1, R2, R3}, 'gene_sets', "rPRG_T_rPRG_H_IEG_Kim", 'out_dir', "results", 'tag', "noSCT");
C  = AS_activity_compare(["<folder 1>", "<folder 2>"]);             % AS_activity result folders (or all_results.csv)
C  = AS_activity_compare(["<folder, gene set A>", "<folder, gene set B>"]);   % folders run with different gene sets
C  = AS_activity_compare(R1, 'gene_sets', ["rPRG_T_rPRG_H", "IEG_Kim"]);    % gene sets of one result
C  = AS_activity_compare({R1, R2}, 'contrasts', [1 2 9], 'units', [1638 2299 2375], 'labels', ["orig", "animal"]);
```

### Inputs and options
- `inputs`: one input, or a cell array or string array of inputs. An input can be:
  - an `AS_activity` table (settings in `R.Properties.UserData`),
  - a result folder,
  - an `all_results.csv` path (settings from the `settings.json` next to it).
- An **item** is one input x one gene set. Items are numbered in input order, then gene-set order (see `C.items`).
- `labels`: one per input. The default is the settings label, e.g. `AS_PCA_F | cell_original | Glass's delta > 0.75 | cluster`.
  - Labels that occur more than once get an extra field ` | input <i>` when those inputs also share a gene set (their items would otherwise have the same name). For example, the same result given twice gives the items `input 1` and `input 2`.
  - Inputs whose labels are all the same but whose gene sets differ (e.g. the same settings run once per gene set) are named by their gene sets.
  - In figures and item names, the ` | ` fields shared by all inputs are dropped from the labels and shown in the titles instead.
- `gene_sets`: `[]` = the gene sets found in every input (others are left out with a warning). If the inputs share no gene set, each input keeps its own gene sets (e.g. two folders run with different gene sets).
  - Gene sets you name: an input that lacks some of them is compared with the others (warning). It is an error if an input has none of them, or if no input has one of them.
- `pairs`:
  - `"auto"` (default): `"same_gene_set"` when every item has an item with the same gene set in another input (e.g. the same gene sets in every input); otherwise `"across_inputs"`, so that no input is left out. It also uses `"across_inputs"` when every same-gene-set pair would pair a cluster-level with a supertype-level item. `"all"` for a single input. The choice is printed.
  - `"same_gene_set"`: every pair of items from different inputs with the same gene set.
  - `"across_inputs"`: every pair of items from different inputs, whatever their gene sets, e.g. a rPRG_T_rPRG_H folder vs a rPRG_T_rPRG_H_IEG_Kim folder.
  - `"all"`: every pair of items, also two gene sets of one input.
  - Items at different levels (cluster vs supertype) are never paired (warning). Items left without a pair for other reasons (with `"same_gene_set"`: no other input has their gene set) are listed in a warning.
  - Errors: only one item (one input with one gene set); `"same_gene_set"` or `"across_inputs"` with a single input; `"same_gene_set"` when no gene set is in two inputs; or no pair left.
- `contrasts`: `[]` = all. Otherwise indices 1-9, or labels such as `"Attack-M vs Control-M"`.
- `out_dir`: `""` = no files. Otherwise files go to `<out_dir>/compare[_<tag>]/`. Earlier `pair<k>_*` figures in that folder are removed first.
- `tag`: suffix for the output folder name.
- `detail`: `"auto"` (default) makes the per-pair figures when there are 8 pairs or fewer; `true` or `false` turns them on or off.
- `units`, `max_units` (80): cell types of the agreement maps.
  - `units` takes cluster ids, cluster labels or supertype labels. At supertype level, cluster ids map to their supertypes only if a cluster-level input is given.
  - By default the map shows every cell type with a significant call in A or B.
  - When more than `max_units` cell types have one, the map keeps the `max_units` with the most shared significant calls (ties: the most significant calls in A or B). The map title says so.
  - Rows are always in cell-type order: cluster id, or supertype label.
- `show`: `[]` = show the figures only when not saving.
- `keep_figures` (false): when saving without showing, figures are closed and `C.fig` is empty unless this is true.

### Statistics
Each pair of items (A, B) is inner-joined on (unit, contrast_i). Tests found in only one item are left out with a warning. This happens with other cell types (e.g. a different `st_file`) or other contrasts. An item with duplicate unit x contrast rows (several runs concatenated into one table) is an error.

**Classes of each test:**
- `NT both`, `NT A`, `NT B`: the call is NT in both items, in A only, or in B only.
- Tests testable by both (neither call is NT):
  - `both UP`, `both DOWN`, `both n.s.`
  - `A only UP` / `A only DOWN`: significant in A, NS in B.
  - `B only UP` / `B only DOWN`: significant in B, NS in A.
  - `opposite`: significant in both, in opposite directions.

**Metrics.** Computed per pair over all contrasts (`pairwise`) and per contrast (`by_contrast`). Unless stated otherwise, they are computed over the n tests testable by both:
- `n_both_testable` = n.
- `n_NT_A_only`, `n_NT_B_only`, `n_NT_both`.
- `n_sig_A`, `n_sig_B`: UP + DOWN calls.
- `n_same_sig`: same significant call in both.
- `n_opposite`.
- `n_any_sig`: significant in A or B.
- `frac_A_in_B` = n_same_sig / n_sig_A, and `frac_B_in_A` = n_same_sig / n_sig_B.
- `jaccard` = n_same_sig / n_any_sig.
- `agreement` = share of tests with the same call (UP, DOWN or NS).
- `kappa`: Cohen's kappa over the categories UP / DOWN / NS.
  - kappa = (agreement - pe) / (1 - pe), with pe = sum over categories c of p_A(c) x p_B(c).
  - It is NaN when n = 0, or when pe = 1 (both items put every test in one and the same category).
- `rho`: Spearman correlation of effect_A and effect_B.
  - It uses the tests testable by both whose two effects are finite (infinite Glass's deltas are left out), and is NaN with fewer than 3 such tests.
  - The effects are Glass's deltas. rho is rank-based, so it also works for results with other effect scales (e.g. AS_v1 cell_ranksum results, which can still be read).
- `n_sig_A_NT_B`, `n_sig_B_NT_A`: significant in one item while the other is NT (counted over all joined tests).
- `n_both_UP`, `n_both_DOWN`, `n_both_NS`, `n_A_only_UP`, `n_A_only_DOWN`, `n_B_only_UP`, `n_B_only_DOWN`.

All ratios are NaN when their denominator is 0.

### Output `C` (struct)
- `items`: item, input, label, gene_set, name (figure label), AS_name, mode, level, threshold, rule, effect_type, subsample, n_units, n_tests, n_UP, n_DOWN, n_NS, n_NT, source (folder, or "table").
- `pairwise`: pair, item_A, item_B, input_A, input_B, name_A, name_B, gene_set_A, gene_set_B, level, then the metrics above.
- `by_contrast`: the same columns plus contrast_i and contrast, one row per pair x contrast.
- `tests`: one row per pair x joined test: pair, gene_set_A, gene_set_B, unit, cluster_id, unit_label, supertype, contrast_i, contrast, call_A, call_B, class, effect_A, effect_B, p_A, p_B, q_A, q_B.
- `calls`: wide table, one row per level x unit x contrast found in any item.
  - Columns: level, unit, cluster_id, unit_label, supertype, contrast_i, contrast, then `call_<k>` and `effect_<k>` for each item k (numbered as in `items`). A value is empty / NaN when the test is not in item k.
  - The input and gene set of column k are in `items` row k.
  - The two items of every pair are on the same row, whether they differ in input or in gene set.
- `confusion`: cell array with one 4 x 4 table per pair. Rows are A_UP / A_DOWN / A_NS / A_NT, columns are B_UP / B_DOWN / B_NS / B_NT.
- `fig`: figure handles: `summary`, `sig_counts`, and `pairs(k).classes` / `.effects` / `.map`.

### Files (`<out_dir>/compare[_<tag>]/`)
- Tables: `items.csv`, `pairwise.csv`, `pairwise_by_contrast.csv`, `pair_tests.csv` (C.tests), `calls_wide.csv` (C.calls), and `confusion.csv` (pair, call_A, B_UP, B_DOWN, B_NS, B_NT).
- `pairwise_summary.png/.pdf`: heatmap of Cohen's kappa.
  - Color runs from 0 to 1; negative values get the 0 color.
  - Each cell shows kappa (k) and the Jaccard index (J). A cell whose kappa is not defined is white and reads `k n/a`, with J still shown. A cell with `-` has no pair (with `same_gene_set`, that gene set is not in both inputs).
  - With `same_gene_set`, rows are input pairs and columns are gene sets. With `across_inputs` or `all`, rows are pairs and there is one column.
- `sig_counts.png/.pdf`: number of cell types with UP calls (left) and DOWN calls (right) per item x contrast.
  - (n) = cell types testable in any contrast.
  - A blank cell with `-` means the contrast is not in that item (inputs with different contrasts). This differs from 0, which means tested with no significant cell type.
- Per pair, when `detail` is on:
  - `pair<k>_classes`: stacked bars per contrast of the classes of the tests significant in A or B, annotated with kappa and same / either.
  - `pair<k>_effects`: effect A vs effect B over the tests testable by both, colored by class. Axes cover the 0.5-99.5th percentiles; points beyond them are drawn at the edge as stars (outlined, so they stand out from the circles).
  - `pair<k>_map`: agreement map of cell types x contrasts with class colors and the codes both+/-, A+/-, B+/-, opp, nt A, nt B, nt (cell types as described under `units`).

### Notes
- Items are compared at one level. To compare clusters with supertypes, run `AS_activity` at both levels and compare within each level.
- Results with subsampling are compared on their majority calls and median effects. The subsampling label is listed in `items`.
- `pair_tests.csv` grows with the number of pairs: about 2 MB per cluster-level pair, 34 MB for 15 pairs.
- `calls_wide.csv` has two columns per item. With 2 inputs x 8 gene sets that is 16 items, so 32 columns on about 10,700 cluster-level rows.
- The result loader is a local function. AS_lib has no shared loader for AS_activity results, so this repeats the small loader of `AS_activity_plot`.


## AS_mode_agreement: cell_original vs animal_ttest across IEG sets and thresholds
How much do the two modes agree, for one score, at each IEG set and Glass's delta threshold?

### Usage
```matlab
o = {'level', "cluster", 'type_label', "HANN", 'as_dir', fpath_AS_pre, 'meta_file', fname.meta, 'st_file', fname.st_file, ...
     'min_cells_replicate', 3};                                     % the AS_activity options of your runs
G = AS_mode_agreement("AS_PCA_all", 'activity', o, 'out_dir', fpath_out);
for s = ["AS_PCA_all", "AS_SCT_PCA_all", "AS_SCT_sPLS", "AS_AUCell", "AS_UCell"]
    AS_mode_agreement(s, 'activity', o, 'out_dir', fpath_out);
end
```

### What it does
- Runs AS_activity once per mode at threshold 0 with every gene set (`save` false), or takes those two results from `results` ({cell_original, animal_ttest}: tables or result folders).
- Derives the calls at each threshold (`thresholds`, default 0, 0.25, 0.5, 0.75, 1) exactly from the threshold-0 calls: significance does not depend on the threshold, so a call stays UP (DOWN) when Glass's delta > t (< -t) and becomes NS otherwise. These are the calls AS_activity gives when run at t. Subsampled runs (`subsample_draws` > 1) are refused for thresholds > 0, because their calls are majorities over draws.
- AS_AUCell and AS_UCell have no effect-size cutoff in cell_original, so only threshold 0 is reported for them; the other threshold columns are empty.
- Computes, per IEG set x threshold, the metrics of AS_activity_compare with A = cell_original and B = animal_ttest, over the tests (cell type x contrast) testable in both: `jaccard`, `frac_A_in_B`, `frac_B_in_A`, `agreement`, `kappa`, and the counts behind them (see "AS_activity_compare: Statistics").

### Outputs (`<out_dir>/mode_agreement_<AS_name>[_<tag>]/`)
- `jaccard.csv`, `frac_A_in_B.csv`, `frac_B_in_A.csv`, `agreement.csv`: one row per IEG set (`IEG_set`, e.g. "IEG-6 rPRG_T_rPRG_H_dPRG_T"), one column per threshold ("0", "0.25", ...); an empty cell = not computed, or undefined (e.g. no call in either mode). Laid out for heatmaps (e.g. a Prism grouped table).
- At high thresholds the call numbers can be small (see `n_sig_A`, `n_sig_B` in `long.csv`), so the ratios there rest on few calls.
- `long.csv`: one row per IEG set x threshold with every metric and count (n_both_testable, n_sig_A, n_sig_B, n_same_sig, n_opposite, n_any_sig, n_sig_A_NT_B, n_sig_B_NT_A).
- `settings_cell_original.json`, `settings_animal_ttest.json`: the AS_activity settings of the two runs.
- About 1-2 minutes per score (two AS_activity runs over the 8 gene sets).

## Robustness: `AS_call_support.m`, `AS_subsample_support.m` and `AS_lopo.m`
Three questions about a chosen specification (score + gene set + Glass's delta threshold):
1. Would nearby specifications call the same cell types? (`AS_call_support`)
2. Would random subsets of the genes of its gene set call the same cell types? (`AS_subsample_support`, with scores from `Step_7_AS_IEG_subsampling.R`)
3. How well does choosing the specification by the benchmark's F1 perform on reference rows that were not used to choose it? (`AS_lopo`)

### Usage
```matlab
% 1. Calls at threshold 0 for every gene set (calls at any higher threshold are derived from them exactly)
R0 = AS_activity("AS_SCT_PCA_F", "cell_original", 0, 'level', "cluster", 'as_dir', ..., 'meta_file', ..., 'st_file', ..., 'plot', "none");
S  = AS_call_support(R0, struct('gene_set', "rPRG_T_rPRG_H_IEG_Kim", 'threshold', 0.75), 'out_dir', "<folder>", 'tag', "SCT_PCA_F_cell");
S  = AS_call_support("<AS_activity folder at threshold 0>", struct('gene_set', {"rPRG_T_rPRG_H_dPRG_T", "rPRG_T_dPRG_T"}, 'threshold', {1, 1}));

% 2. Nested cross-validation of the benchmark's choice, from an AS_benchmark output folder
fx = struct('gene_set', {"rPRG_T_rPRG_H_IEG_Kim", "rPRG_T_rPRG_H_dPRG_T"}, 'score', {"AS_SCT_PCA_F", "AS_PCA_all"}, 'threshold', {0.75, 1});
L  = AS_lopo("<benchmark folder>/All", 'fixed', fx, 'out_dir', "<folder>", 'tag', "paradigm");
L  = AS_lopo("<benchmark folder>/All", 'fixed', fx, 'folds', "row", 'out_dir', "<folder>", 'tag', "row");
```
Use the settings of the benchmark run for the AS_activity runs (as_dir, meta_file, st_file, min_cells_replicate, thr_num_*), so that both describe the same calls.

**Optional: the same analyses with within-cell-type BH for animal_ttest** (2026-10-26; the rebuttal keeps nominal p < 0.05 as the replicate-level rule and quotes only the number of cluster calls that survive this correction, 217 of 528). Add `'p_adjust', "BH_within", 'contrasts', [1 2 4 5 6 8 9]` to the AS_activity options of the threshold-0 run, of AS_subsample_support (`'activity'`) and of AS_mode_agreement (`'activity'`). Running on the 7 contrasts matters, because the BH family is the run's contrasts: the default 1:9 would correct over 9. For AS_lopo, use the benchmark folder made with `animal_p_adjust` "BH_within" (`All_BHwithin`). The 2026-10-26 results carry the tag `_BHwithin`: `activity/All/AS_PCA_all/animal_ttest_cluster_glass0_BHwithin_c1-2-4-5-6-8-9_...`, `support_AS_PCA_all_animal_ttest_c7_BHwithin/`, `subsample_c7_BHwithin/` (animal_ttest only; the cell-level draws are in `subsample_c7/`), `lopo_paradigm_ED13b_BHwithin/`, `lopo_row_ED13b_BHwithin/`, and `results/AS_mode_agreement_{cl,st}/mode_agreement_<score>_c7_BHwithin/`.

### AS_call_support
- **Input.** One AS_activity result at threshold 0 that has every gene set of the neighborhood, from a single draw (a result that combines several subsampled draws, `subsample_draws` > 1, is refused: its calls are majorities over draws). Significance does not depend on the threshold, so a call at threshold t is derived exactly: UP stays UP when Glass's delta > t, DOWN stays DOWN when it is < -t, and both become NS otherwise. (AUCell/UCell in cell_original have no effect-size cutoff; their calls are the same at every threshold.)
- **Neighborhood.** `gene_sets` ([] = every gene set in the input) x `thresholds` ([0.5 0.75 1]; the reference thresholds are added), with the same score, mode, level and settings: 24 specifications for 8 gene sets.
- **Support of a reference call** (cell type x contrast called UP or DOWN by the reference): the share of the other specifications that make the same call. A specification where the test is NT counts as not making it (`n_NT`). `support_gene_sets` uses only the other gene sets at the reference threshold, and `support_thresholds` only the other thresholds of the reference gene set.
- **Reading it.**
  - Support rises with the reference threshold: a stricter reference makes fewer calls, with larger effects, and more of the neighbors are more lenient than it. Compare references at the same threshold (give several references, e.g. each at 0.75 and at 1), or on the gene-set columns (`support_gene_sets`, `*_gene_sets`), which vary only the gene set.
  - Read support together with the share of the neighbors' calls that the reference makes (`precision`, in brackets in the figure), or with the Jaccard index, which counts both.
  - For a reference at the highest threshold of the neighborhood, the lower thresholds always make its calls: `support_thresholds` and `recall_mean_thresholds` are 1 by construction. Use `jaccard_mean_thresholds` for that axis.
- **Outputs** (`<out_dir>/support[_<tag>]/`):
  - `summary.csv`: per reference: calls (UP, DOWN), median support, shares of calls with support >= 0.5 / 0.75 / 0.9 / 1, the median support and the share >= 0.75 over the other gene sets only (`support_gene_sets_*`), and the mean recall, precision and Jaccard index over the other gene sets (same threshold) and over the other thresholds (same gene set);
  - `neighbors.csv`: per reference x specification: calls, calls shared with the reference, opposite calls, reference calls that are NT there, recall (share of the reference calls made), precision (share of its calls that the reference makes), Jaccard, Cohen's kappa over the tests testable in both;
  - `calls.csv`: per reference call: cell type, contrast, call, Glass's delta and the q or p value the calls were made on, support, support_gene_sets, support_thresholds, n_NT, and the range of Glass's delta over the gene sets;
  - `by_contrast.csv`: per reference x contrast: calls, median support, share with support >= 0.75;
  - `consensus.csv`: every cell type x contrast called by any specification: the share of specifications calling it UP and DOWN, and the reference calls;
  - `support_ref<k>.png/.pdf`: share of the reference calls made by every specification (gene set x threshold), and the histogram of the support.

### Random gene subsets: `Step_7_AS_IEG_subsampling.R` and `AS_subsample_support.m`
How much do the calls depend on which genes of the IEG set enter the score, with every other choice held fixed?
1. **Scores (R, on the cluster).** `Step_7_AS_IEG_subsampling.R` recomputes AS_PCA_all of one gene set (`gs_sub`, default IEG-6 `rPRG_T_rPRG_H_dPRG_T`) from random subsets of its genes: `n_draws` (20) draws for each of `fractions` (0.5, 0.7, 0.9). Everything else is as in `Step_6_AS_benchmarking_v3.R`: the cells per cell type, NormalizeData, ScaleData with `nCount_RNA` and `percent.mt` regressed, RunPCA, and the axis rule (the PC most correlated with the summed major IEGs, signed so that higher = more active).
   - A draw is drawn once from the set's genes in the object and used for every cell type, so it is an alternative gene set. In each cell type the PCA uses the draw's expressed genes (at least 3).
   - `ref_genes` "full" (default): the axis reference is the major IEGs of the full set in every draw, so only the genes entering the PCA change. "subset": the major IEGs in the draw (a draw without them gives no score). `keep_major` TRUE always keeps the major IEGs in the draws.
   - Output folder `<Activity_score>/<type_tag>_subsample_<gene_set>/`: `activity_scores_wide.csv` (cell, cell_type, condition, `full`, then one column per draw, e.g. `f50_d01`; empty = no score; about 0.6 GB for 60 draws), `subsample_genes.csv` (the genes of every draw), `subsample_info.csv` (per cell type x draw: genes used, PC, % variance, correlation with the full-set score), `subsample_settings.csv`, and `full_vs_benchmark.csv`, which compares the `full` column with AS_PCA_all of the benchmark run's score file (they should agree to rounding, about 1e-13; `n_there_not_here` counts benchmark cells of cell types that failed here).
2. **Calls (MATLAB).** `AS_subsample_support(sub_dir, 'activity', o, 'out_dir', ...)` writes one score file per draw into a temporary folder, runs AS_activity on the full set and every draw (one run per mode; `o` = the benchmark run's AS_activity options, e.g. `min_cells_replicate` 3), and runs AS_call_support for each fraction with the draws as the neighborhood.
   ```matlab
   o = {'level', "cluster", 'meta_file', fname.meta, 'st_file', fname.st_file, 'min_cells_replicate', 3, 'min_replicates', 2, ...
        'thr_num_cl', 10, 'thr_num_st', 20, 'thr_num_b', 15, 'alpha', 0.05};
   S = AS_subsample_support("<Activity_score>/st_rf_F_xlarge_HVG_subsample_rPRG_T_rPRG_H_dPRG_T", 'activity', o, ...
                            'out_dir', "results/robustness/st_rf_F_xlarge_HVG");
   o = [o, {'contrasts', [1 2 4 5 6 8 9]}];                       % only some contrasts (AS_activity option)
   S = AS_subsample_support("<...>", 'activity', o, 'out_dir', "results/robustness/st_rf_F_xlarge_HVG", 'tag', "c7");   % -> subsample_c7/
   ```
   - The support of a full-set call is the share of the draws of a fraction that make the same call (a draw where the test is NT counts as not making it).
   - Outputs (`<out_dir>/subsample[_<tag>]/`): `summary.csv` (mode x fraction: calls of the full set, median calls per draw, median support, shares of calls with support >= 0.5 / 0.75 / 0.9 / 1, median recall, precision and Jaccard index of the draws with the full set, and the median score correlation from `subsample_info.csv`); `draws.csv` (mode x draw); `calls.csv` (every full-set call, with its support per fraction); `subsample.png/.pdf`; and the AS_call_support folders `support_<mode>_f<pct>/`.
   - A draw that is NT for a test (no score there, e.g. under `ref_genes` "subset") counts as not making the call.
   - About 15 minutes for 60 draws and both modes. The per-draw files (about 58 MB each, 3.5 GB for 60 draws) go to a temporary folder that is deleted at the end; with `work_dir` they are kept in `<work_dir>/subsample_scores_<gene_set>/`.
   - The R script takes about 30-60 minutes on the full data (61 PCAs per cell type).

### AS_lopo
- **Input.** An AS_benchmark output folder (`calls_<mode>.csv`). Score names from before v3 are read with the v3 names.
- **Rows.** The evaluable reference rows of AS_benchmark: rows that are NT for any specification are left out.
- **Candidates.** Every unsupervised gene set x score x threshold in the results (or those in `gene_sets`, `scores`, `thresholds`). AS_SCT_sPLS is never a candidate.
- **Choice.** As in AS_benchmark: the highest F1, ties broken by MCC, then AUROC (AUROC is not computed for cell_original and counts as 0). AS_benchmark chooses per threshold; here the choice is over all thresholds as well.
  - `tie_break` "stringent" (2026-10-26): the highest F1, then the highest threshold; remaining ties are averaged as below.
  - `select_mode` (2026-10-26; "" = each mode chooses on its own calls): the mode whose calls make the choice for every mode. For example, `'select_mode', "cell_original"` chooses on the cell-level benchmark (training rows: its rows outside the held-out fold) and scores both modes on their held-out rows. `summary.csv` then also gives `n_insample_chosen`, `insample_chosen_F1` and `insample_chosen_MCC`: the specifications chosen on all rows of the selection mode, scored on this mode's rows.
  - With the defaults, every table is the same as before; `summary.csv` only has the extra columns `select_mode`, `tie_break`, `n_insample_chosen`, `insample_chosen_F1` and `insample_chosen_MCC`.
  - Example (exploratory, BH_within benchmark; output folders `lopo_*_ED13b_BHwithin_cellsel`): `AS_lopo(B, 'scores', ["AS_PCA_all", "AS_SCT_PCA_all", "AS_AUCell", "AS_UCell"], 'fixed', fx, 'folds', "paradigm", 'select_mode', "cell_original", 'tie_break', "stringent", 'out_dir', RO, 'tag', "paradigm_ED13b_BHwithin_cellsel")`, and the same with `'folds', "row"`.
- **Nested estimate.** For each fold (`folds` "paradigm": male, female, fear, feeding, maternal; or "row": one reference row), the choice is made on the rows of the other folds, and the chosen specification is scored on the held-out rows. The held-out TP/FP/FN/TN are pooled over the folds, giving `nested_F1` and `nested_MCC`.
  - Many specifications tie for the best training score (F1, then MCC, then AUROC). `nested_F1` is the F1 of the held-out counts averaged over all tied specifications (the expected counts when choosing among them at random); `nested_F1_first_of_ties` uses the first tied specification in candidate order (threshold, then score, then gene set).
  - Compare with `insample_best_F1` (the benchmark's maximum, chosen and scored on the same rows) and `baseline_F1` (calling every row UP). When most rows are activations, the all-UP F1 is high (e.g. 0.79 for 15 activations in 23 rows); MCC (0 for all-UP) is then the more informative measure.
- **Outputs** (`<out_dir>/lopo[_<tag>]/`):
  - `summary.csv`: per mode: rows, activations, candidates, in-sample best F1 and how many specifications tie for it after the MCC and AUROC tie-breaks, nested F1 and MCC (tie-averaged and first of ties), the all-UP baseline, and the pooled nested counts;
  - `folds.csv`: per mode x fold: held-out rows, number of tied best specifications, the first of them, held-out counts (first, and averaged over the ties), the training F1 of the first tied specification, and the training rank of every `fixed` specification and whether it is among the tied best;
  - `selected.csv`: the tied best specifications of every fold;
  - `fixed.csv`: per mode x fixed specification: counts, F1, MCC and F1 rank on all rows, whether it is a best one, and TP/FP/FN/TN per paradigm;
  - `neighborhood.csv`: per mode x fixed specification: the F1 distribution (min, quartiles, max) over its neighborhood (same score, every gene set x `neighborhood_thresholds`), and the share of it with an F1 at least as high.

## AS_lib: shared code
Static methods, called as `AS_lib.<name>(...)`:

| method | purpose |
|---|---|
| `paths` | default input files and folders; `code_dir` = the folder of `AS_lib.m` (default outputs) |
| `design` | conditions, the 9 contrasts (`pairs`, `pair_label`), `family_pairs`, gene sets, scores, score labels, supervised flags, rank scores, score aliases (names before v3), modes |
| `parse_contrasts` | contrast indices from indices or labels |
| `load_meta` | metadata (cluster ids from labels when needed, conditions, animals left out, A/P half or ROIs) |
| `read_supertype_list`, `read_scores`, `match_scores` | inputs; scored cells matched to the metadata |
| `score_columns`, `renamed_scores` | the scores in a score file; score names from before activity_score.R v3 under the v3 names (`D.score_aliases`) |
| `units` | cells of every cluster or supertype; `seed_key` for subsampling |
| `replicate_counts`, `animal_means`, `animal_ttest`, `bh`, `glass_delta` | test statistics |
| `original_unit`, `original_calls` | the previous rules in one cell type, and their calls |
| `subsample_settings`, `subsample_units`, `unit_seed`, `majority`, `median_draws` | per-replicate subsampling and combining the draws |
| `write_json`, `ternary` | small helpers |

AS_benchmark and AS_activity use the same functions, so the same test gives the same numbers in both.

## Changes from AS_v1
- **Modes.** Only `cell_original` and `animal_ttest`. `cell_ranksum` and everything that only it used are gone:
  - AS_activity: the option `min_cells` (passing it is now an error), and the rank-sum branch;
  - AS_benchmark: the settings `delta_grid`, `delta_primary`, `q_thr`, `min_cells`, `family_pairs` and `run_null`; the per-cell rank-sum statistics; `reference_tests_cell_ranksum.csv`;
  - AS_lib: `ranksum_tails`; `replicate_counts` returns only the number of animals with >= `min_cells_replicate` cells.
- **Null calibration removed.** It tested two halves of the animals of one condition with the cell-level rank-sum test of cell_ranksum, so `null_calibration.csv` and `run_null` are gone. AS_v1 has it.
- **`AS_benchmark_results.mat`** no longer has the variable `null_tab`, and its `settings` struct no longer has `delta_grid`, `delta_primary`, `q_thr`, `min_cells`, `family_pairs` and `run_null`. Scripts that read these from a results file need to change.
- **Benchmark statistics.** The cell and animal counts of animal_ttest are computed only for the reference tests, together with the t-tests (one function, `animal_stats`). This is faster and gives the same numbers.
- **Bootstrap CIs** are seeded per mode x threshold (`rng(1, 'twister')`), so they no longer depend on the order of `modes` or on the grid. The point metrics are unchanged.
- **Benchmark defaults** match AS_activity: `min_cells_replicate` 5, `thr_num_st` 20, `thr_num_b` 15.
- **Paths.** `AS_lib.paths().as_v1` is now `code_dir`, the folder of `AS_lib.m`; default outputs go to `<code_dir>/results/`. The other paths are those of AS_v1 on 2026-10-14 (scores `supertype_rf_new_v1`, metadata `meta_Neuron_scVI.HY_EA_all.csv`, reference table v4).
- **Folder names** of AS_activity are unchanged, except the `<AS_name>` folder of the two renamed scores (`AS_PCA_F/`, `AS_SCT_PCA_F/`; see "Scores"). The settings tags still compare with the same fixed reference values as AS_v1 (min_replicates 2, min_cells_replicate 3, thr_num_* 10), so runs with the current defaults carry `_mincellrep5_numst20_numb15`.
- **AS_activity_compare** (2026-10-15) also compares results with different gene sets, e.g. two folders run with rPRG_T_rPRG_H and rPRG_T_rPRG_H_IEG_Kim, which was an error before. The new default `pairs` "auto" chooses `same_gene_set` whenever the AS_v1 default worked, so those comparisons give the same results; a single input now defaults to `all`. With `gene_sets` named, an input that lacks some of them is now compared with the others (warning) instead of an error. The new option `across_inputs` pairs items of different inputs whatever their gene sets.
- **Scores** (2026-10-17): the 7 scores of `activity_score.R` v3 (`AS_SCT_PCA_all` is new; `AS_noSCT_PCA` and `AS_SCT_PCA` are now `AS_PCA_F` and `AS_SCT_PCA_F`; labels "PCA (all)", "PCA (all_SCT)", "PCA (filtered)", "PCA (filtered_SCT)"). Score folders from before v3 are read with the new names, so `metrics.csv`, calls, figures and `AS_activity` folders use the new names for them too; their numbers are unchanged. See "Scores".
- **Robustness** (2026-10-17): new `AS_call_support.m`, `AS_lopo.m` and `AS_subsample_support.m` (with `Step_7_AS_IEG_subsampling.R`); see "Robustness".
- **AS_mode_agreement** (2026-10-22): new; cell_original vs animal_ttest agreement per IEG set x Glass's delta threshold, as CSV tables.
- **AS_activity `roi_d`** (2026-10-20): differential activity scores from the cells of chosen ROIs only (`roi_d` "ROI-k"); results in `ROI-k/` (e.g. `ROI-2/`, `ROI-1+3/`) next to `All/`. AS_benchmark is unchanged.
- **Within-cell-type BH for animal_ttest** (2026-10-26): AS_activity `p_adjust` "BH_within" (BH per direction within each cell type over the run's contrasts; folder tag `_BHwithin`) and AS_benchmark `animal_p_adjust` "BH_within" with `animal_bh_contrasts` (output folder `<tag>_BHwithin`; `reference_tests_animal_ttest.csv` has the new column `q_up`). With the defaults ("none") every call and metric is unchanged.
- **AS_lib.original_unit** (2026-10-17): a one-cell unit whose score is missing no longer stops cell_original with an accumarray error (the cell index is kept a column).
- **Unchanged:** AS_activity_plot (apart from the Cliff's delta colour scale default), AS_benchmark_figures (comments and examples, and since 2026-10-17 underscores in score labels are shown as such), the cell_original and animal_ttest statistics, subsampling, and `AS_v1/activity_score.R` (the 6-score version; v3, with 7 scores, is `Step_6_AS_benchmarking_v3.R`).
