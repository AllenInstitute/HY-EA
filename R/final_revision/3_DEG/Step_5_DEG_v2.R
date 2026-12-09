suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(edgeR)
  library(dplyr)
})

setwd(file.path(fpath_out_new, "Analysis"))
ind_BOI <- cbind(c(1, 1, 2, 4, 6, 8, 8, 9, 11),     # reference condition (index into Behav.levels)
                 c(2, 3, 3, 5, 7, 9, 10, 10, 12))   # test condition
ident.beh   <- "Exp_condition_F"                    # condition column
rep_key     <- "Exp_condition_d"                    # biological replicate (animal) column: one condition per replicate
type.levels <- c("rf_AIT21_subclass_id_label", "rf_AIT21_supertype_id_label", "rf_AIT21_cluster_id_label")
type.tags   <- c("sc", "st", "cl")                  # used in the cell-type CSV file names
ind_COI     <- 3                                    # which type.levels to test; the paper's run used 1, 2 and 3 in turn (lines 213-219 read all three)
# edgeR_opt   <- "QLF"                                # "LRT" or "QLF"
edgeR_opt   <- "LRT"                                # "LRT" or "QLF"
thr_FDR <- 0.05; thr_FC <- 1.5
prep_mode     <- "per_condition"                            # cell-type filter, see DE_prep below
thr_nCell_cl  <- c(40, 20, 10)                       # min cells per cell type ("total", "per_condition")
thr_nCell_rep <- c(20, 10, 5)                       # min cells per replicate ("per_rep", "every_rep")
thr_nRep      <- 2                                  # min replicates per condition for a cell type to be tested
# Gene sets of interest (GOI): each gets its own DEG csv and up/down counts in the summary
# GOI_list <- list(IEG = Reduce(union, list(IEGs.Tyssowski_1, IEGs.Tyssowski_2, IEGs.Hrvatin_1, IEGs.Kim)))
GOI_list <- list(IEG = genes.IEGs)   # NOTE: genes.IEGs is IEG-7 (IEGs.Tyssowski_1, IEGs.Hrvatin_1 and IEGs.Kim; R/Fig_pre_DW.R). The IEG-6 split of Extended Data Figs 11b and 14 is made in Matlab/final_revision/HY_EA_Rev_Fig_S17_v3.m.

dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_scVI.HY_EA_",fname_post,".rda"))
obj <- Neuron_scVI.HY_EA

ct_dir  <- paste0(fpath_out_new,"/Data/csv/cell_type_info/",fname_post)
ct_file <- function(k) {
  file.path(ct_dir, paste0("behavior_", type.tags[ind_COI], "_", ind_BOI[k, 1], "_", ind_BOI[k, 2], ".csv"))
}

####################################################################################
# DE_prep - cell types to test for each pair of conditions (conds = c(ref, test)):
#   "total"         >= min_cells cells of the type in the two conditions combined
#   "per_condition" >= min_cells cells of the type in each of the two conditions
#   "per_rep"       >= min_rep replicates per condition with >= min_cells_rep cells each
#   "every_rep"     >= min_cells_rep cells in EVERY replicate of the two conditions
#                   (replicates = all rep_key values with any cells in those conditions)
select_cell_types <- function(meta, type_col, cond_col, rep_col, conds, mode,
                              min_cells, min_cells_rep, min_rep) {
  in_conds <- meta[[cond_col]] %in% conds & !is.na(meta[[rep_col]])
  m    <- meta[in_conds & !is.na(meta[[type_col]]) & meta[[type_col]] != "", , drop = FALSE]
  type <- as.character(m[[type_col]])
  keep <- switch(mode,
                 total = {
                   n <- table(type)
                   names(n)[n >= min_cells]
                 },
                 per_condition = {
                   tab <- table(type, factor(as.character(m[[cond_col]]), levels = conds))
                   rownames(tab)[rowSums(tab < min_cells) == 0]
                 },
                 per_rep = {
                   tab      <- table(type, as.character(m[[rep_col]]))                      # cell type x replicate
                   rep_cond <- as.character(m[[cond_col]])[match(colnames(tab), as.character(m[[rep_col]]))]
                   n_ok     <- do.call(cbind, lapply(conds, function(cnd)                   # usable replicates per condition
                     rowSums(tab[, rep_cond == cnd, drop = FALSE] >= min_cells_rep)))
                   rownames(tab)[rowSums(n_ok >= min_rep) == length(conds)]
                 },
                 every_rep = {
                   reps <- sort(unique(as.character(meta[[rep_col]][in_conds])))
                   tab  <- table(type, factor(as.character(m[[rep_col]]), levels = reps))
                   rownames(tab)[rowSums(tab < min_cells_rep) == 0]
                 },
                 stop("prep_mode must be 'total', 'per_condition', 'per_rep' or 'every_rep', got: ", mode))
  sort(keep)
}

if(!file.exists(ct_dir)) dir.create(ct_dir, recursive = TRUE, showWarnings = FALSE)
for (k in seq_len(nrow(ind_BOI))) {
  cl.id_label <- select_cell_types(obj@meta.data, type.levels[ind_COI], ident.beh, rep_key,
                                   Behav.levels[ind_BOI[k, ]], prep_mode,
                                   thr_nCell_cl[ind_COI], thr_nCell_rep[ind_COI], thr_nRep)
  write.csv(data.frame(cell_type = cl.id_label), file = ct_file(k), row.names = FALSE)
  message(sprintf("%s vs %s: %d cell types", Behav.levels[ind_BOI[k, 2]], Behav.levels[ind_BOI[k, 1]],
                  length(cl.id_label)))
}

####################################################################################
# DE - pseudo-bulk per replicate, edgeR test vs ref. A replicate is used if it has
# >= min_cells_rep cells of the cell type (default 1: any cells); the cell type is
# tested if at least min_rep replicates per condition are used. Replicates of the
# two conditions that are not used are returned in attr(result, "reps_dropped").
pseudobulk_edger <- function(counts, meta, type_col, type_i, test, ref, rep_key, cond_col,
                             edgeR_opt = "LRT", min_rep = 2, min_cells_rep = 1) {
  m <- meta[meta[[type_col]] %in% type_i & meta[[cond_col]] %in% c(test, ref) &
              !is.na(meta[[rep_key]]), , drop = FALSE]
  
  # Each replicate (animal) must belong to exactly one condition
  rep_cond <- lapply(split(as.character(m[[cond_col]]), as.character(m[[rep_key]])), unique)
  mixed    <- names(rep_cond)[lengths(rep_cond) > 1]
  if (length(mixed) > 0) {
    stop(rep_key, " is not a replicate ID: ", paste(head(mixed, 5), collapse = ", "),
         " contain cells from both conditions")
  }
  
  # Replicates without (enough) cells of this cell type are not used
  all_reps     <- sort(unique(as.character(meta[[rep_key]][meta[[cond_col]] %in% c(test, ref)])))
  all_reps     <- all_reps[!is.na(all_reps)]
  n_per_rep    <- table(factor(as.character(m[[rep_key]]), levels = all_reps))
  reps_dropped <- names(n_per_rep)[n_per_rep < min_cells_rep]
  m   <- m[!as.character(m[[rep_key]]) %in% reps_dropped, , drop = FALSE]
  rep <- factor(m[[rep_key]])
  cond <- factor(vapply(rep_cond[levels(rep)], `[`, "", 1), levels = c(ref, test))
  if (nlevels(droplevels(cond)) < 2 || min(table(cond)) < min_rep) return(NULL)
  
  # Sum counts per replicate (sparse genes x cells  %*%  cells x replicates)
  pb <- as.matrix(counts[, rownames(m), drop = FALSE] %*% t(fac2sparse(rep)))
  
  y    <- DGEList(counts = pb, group = cond)
  keep <- filterByExpr(y, group = cond)
  if (sum(keep) == 0) return(NULL)
  y   <- y[keep, , keep.lib.sizes = FALSE]
  y   <- calcNormFactors(y)
  des <- model.matrix(~ cond)                       # coef 2 = test vs ref
  y   <- estimateDisp(y, des)
  result <- switch(edgeR_opt,
                   QLF = glmQLFTest(glmQLFit(y, des), coef = 2),
                   LRT = glmLRT(glmFit(y, des), coef = 2),
                   stop("edgeR_opt must be 'QLF' or 'LRT', got: ", edgeR_opt))
  tt <- topTags(result, n = Inf)$table
  
  n_cells <- table(factor(as.character(m[[cond_col]]), levels = c(ref, test)))   # cells actually used
  out <- data.frame(gene         = rownames(tt),
                    log2FC       = tt$logFC,                  # edgeR logFC is already log2
                    logCPM       = tt$logCPM,
                    stat         = if (edgeR_opt == "LRT") tt$LR else tt$F,
                    PValue       = tt$PValue,
                    FDR          = tt$FDR,
                    n_rep_test   = sum(cond == test),
                    n_rep_ref    = sum(cond == ref),
                    n_cells_test = as.integer(n_cells[test]),
                    n_cells_ref  = as.integer(n_cells[ref]),
                    row.names    = NULL)
  attr(out, "reps_dropped") <- reps_dropped
  out
}

# Per-replicate cell minimum in the DE step: only the per-replicate prep modes use one
min_cells_rep <- if (prep_mode %in% c("per_rep", "every_rep")) thr_nCell_rep[ind_COI] else 1

all_res <- list()
rep_log <- list()
Idents(obj) <- ident.beh
for (j in seq_len(nrow(ind_BOI))) {
  test <- Behav.levels[ind_BOI[j, 2]]
  ref  <- Behav.levels[ind_BOI[j, 1]]
  contrast_lab <- paste0(test, " vs ", ref)         # log2FC = log2(test / ref)
  cell_types   <- read.csv(ct_file(j))$cell_type
  if (length(cell_types) == 0) next
  message("# ", contrast_lab, ": ", length(cell_types), " cell types")
  
  temp.data <- subset(obj, idents = c(test, ref))
  temp.data <- JoinLayers(temp.data)
  counts    <- LayerData(temp.data, assay = "RNA", layer = "counts")
  meta      <- temp.data@meta.data
  
  for (COI in cell_types) {
    tmp <- tryCatch(pseudobulk_edger(counts, meta, type.levels[ind_COI], COI, test, ref,
                                     rep_key, ident.beh, edgeR_opt,
                                     min_rep = thr_nRep, min_cells_rep = min_cells_rep),
                    error = function(e) { message("  ", COI, ": ", conditionMessage(e)); NULL })
    if (is.null(tmp) || nrow(tmp) == 0) next        # skip cell types that couldn't be tested
    key <- paste0(COI, " || ", contrast_lab)
    rep_log[[key]] <- data.frame(contrast = contrast_lab, cell_type = COI,
                                 n_rep_dropped = length(attr(tmp, "reps_dropped")),
                                 reps_dropped  = paste(attr(tmp, "reps_dropped"), collapse = ", "))
    all_res[[key]] <- data.frame(cell_type = COI, contrast = contrast_lab, tmp)
  }
}
results <- bind_rows(all_res)
rep_log <- bind_rows(rep_log)
results$sig <- results$FDR < thr_FDR & abs(results$log2FC) > log2(thr_FC)

OUT_dir = paste0("DEG/",fname_post)
if(!file.exists(OUT_dir)) dir.create(OUT_dir, recursive = TRUE, showWarnings = FALSE)
de_tag <- paste0(type.tags[ind_COI], "_", edgeR_opt)
write.csv(results, paste0(OUT_dir,"/pseudobulk_edgeR_", de_tag, ".csv"),row.names = FALSE)
de_summary <- results %>%
  group_by(contrast, cell_type) %>%
  summarise(n_genes_tested = n(), n_up = sum(sig & log2FC > 0), n_down = sum(sig & log2FC < 0),
            n_rep_test = first(n_rep_test), n_rep_ref = first(n_rep_ref),
            n_cells_test = first(n_cells_test), n_cells_ref = first(n_cells_ref), .groups = "drop")

# GOI: DEG results of each gene set (all tested genes of the set; sig marks the DEGs),
# and the number of tested / up / down genes of the set per contrast x cell type
for (gn in names(GOI_list)) {
  goi <- GOI_list[[gn]]
  message(sprintf("GOI '%s': %d genes, %d in the data, %d tested in >= 1 cell type", gn, length(goi),
                  sum(goi %in% rownames(obj)), length(intersect(goi, results$gene))))
  res_goi <- results[results$gene %in% goi, ] %>% arrange(contrast, cell_type, FDR)
  write.csv(res_goi, paste0(OUT_dir,"/pseudobulk_edgeR_", de_tag, "_GOI_", gn, ".csv"), row.names = FALSE)
  cols <- paste0(c("n_GOI_tested_", "n_up_", "n_down_"), gn)
  goi_counts <- res_goi %>%
    group_by(contrast, cell_type) %>%
    summarise(!!cols[1] := n(), !!cols[2] := sum(sig & log2FC > 0), !!cols[3] := sum(sig & log2FC < 0),
              .groups = "drop")
  de_summary <- de_summary %>%
    left_join(goi_counts, by = c("contrast", "cell_type")) %>%
    mutate(across(all_of(cols), ~ coalesce(.x, 0L)))     # no gene of the set tested -> 0
}
de_summary <- left_join(de_summary, rep_log, by = c("contrast", "cell_type"))
write.csv(de_summary, paste0(OUT_dir,"/pseudobulk_edgeR_", de_tag, "_summary.csv"),row.names = FALSE)
print(de_summary, n = 50)

####################################################################################
for (ind_COI in 1:length(type.tags)) {
  # ind_COI     <- 1                                    # which type.levels to test
  info.DE.all <- read.csv(paste0("DEG/",fname_post,"/pseudobulk_edgeR_", type.tags[ind_COI], "_", edgeR_opt, ".csv"), header = TRUE)
  info.DE <- info.DE.all %>% filter(sig %in% TRUE) %>% arrange(contrast, cell_type, FDR)
  fname_DE <- paste0("DEG/",fname_post,"/pseudobulk_edgeR_", type.tags[ind_COI], "_", edgeR_opt, "_sig.csv")
  write.csv(info.DE, fname_DE, row.names = FALSE)
}