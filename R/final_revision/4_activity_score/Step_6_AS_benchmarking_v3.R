# Activity (IEG) score benchmarking per cell type.
#
# For each cell type and each IEG gene set:
#   Stage 1  PCA on the expressed IEGs (RNA, regressed scale.data); the PC most correlated
#            with the summed "major IEGs" defines the activity axis; JackStraw keeps the
#            IEGs with p < js_p on that PC ("filtered IEGs").
#   Stage 2  Activity scores (7; v3 adds AS_SCT_PCA_all and renames the filtered PCA scores):
#              AS_PCA_all      PCA on all expressed IEGs, RNA scale.data (the stage-1 axis)
#              AS_SCT_PCA_all  PCA on all expressed IEGs, SCT residuals             (new in v3)
#              AS_PCA_F        PCA on filtered IEGs, RNA scale.data   (v2: AS_noSCT_PCA)
#              AS_SCT_PCA_F    PCA on filtered IEGs, SCT residuals    (v2: AS_SCT_PCA)
#              AS_SCT_sPLS     sPLS-DA on SCT residuals of the filtered IEGs, condition as outcome
#              AS_AUCell       AUCell (rank-based, counts)
#              AS_UCell        UCell  (rank-based, counts)
#            Each PCA / sPLS score is the component most correlated with the major-IEG
#            sum, sign-flipped so that higher = more active; loadings get the same sign.
#            The six v2 scores are computed exactly as in v2.
#   scores_to_run (Settings) computes only some scores, e.g. the new AS_SCT_PCA_all, and merges them into the
#   existing output files (also files written by v2), keeping their other columns; see "Outputs".
#
# Run after defining fpath_out_new and the IEG vectors (IEGs.Tyssowski_1, IEGs.Tyssowski_2,
# IEGs.Hrvatin_1, IEGs.Kim). The script loads Neuron_scVI.HY_EA and st.df.act itself (lines 32 and 34).
#

for (p in c("mixOmics", "AUCell", "UCell")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Package '", p, "' is required")
}

dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_scVI.HY_EA_",fname_post,".rda"))
obj <- Neuron_scVI.HY_EA
st.df.act <- read.csv(paste0(fpath_out_new,"/Data/csv/cell_type_info/",fname_post,"/st.df.act_rf.csv"), header = TRUE)
st.df.act$X <- NULL

# dat.name = "F"; 
# load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN_F.HY_EA_",dat.name,".rda"))
# obj <- NN_F.HY_EA
# st.df.act <- read.csv(paste0(fpath_out_new, "/Data/csv/cell_type_info/NN_",dat.name,"/st.df.act.NN_HANN.csv"), header = TRUE)   # NOTE: folder written by R/HY_EA_Rev_Fig_S16_v3.R
# st.df.act$X <- NULL

# dat.name = "F"; ind_roi_d = 4
# load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN_F.HY_EA_",dat.name,".rda"))
# Idents(NN_F.HY_EA) <- "roi_d"
# obj <- subset(NN_F.HY_EA, idents = roi_d.levels[ind_roi_d]) 
# write.csv(obj@meta.data, file = paste0(fpath_out_new,"/Data/csv/meta_NN_F.HY_EA_",dat.name,"_",roi_d.levels[ind_roi_d],".csv"))
# 
# st.df.act <- read.csv(paste0(fpath_out_new, "/Data/csv/cell_type_info/","NN_",dat.name,
#                              "/st.df.act.NN_HANN.csv"), header = TRUE); st.df.act$X <- NULL

################################################################################################################
# Settings
# type_col     <- "HANN_AIT21_supertype_id_label"
# type_tag     <- paste0("st_HANN_NN_",dat.name,"_",roi_d.levels[ind_roi_d]); type_tag   # NOTE: all ROIs (lines 37-41): paste0("st_HANN_NN_",dat.name,"_All"); tags as read by run_AS_activity_NN.m
type_col     <- "rf_AIT21_supertype_id_label"     # cell-type level of the cell types below
type_tag     <- paste0("st_rf_",fname_post)        # used in output folder names
# type_tag     <- paste0("st_rf_",fname_post,"_s")        
cell_types   <- st.df.act$supertype_id_label      # cell types to score
cond_col     <- "Exp_condition_F"                  # behavioral condition (sPLS-DA outcome)
regress_vars <- c("nCount_RNA", "percent.mt")     # regressed in ScaleData (RNA)
sct_regress  <- c("nCount_RNA", "percent.mt")     # regressed from the SCT residuals
npcs         <- 15                                # PCs computed (all PCA steps)
pca_approx   <- TRUE                              # irlba (Seurat default); FALSE = exact SVD (prcomp, centered)
js_reps      <- 100; js_prop <- 0.1; js_p <- 0.01 # JackStraw
min_cells_type <- 50                              # skip cell types with fewer cells
min_cells_gene <- 1                               # gene must be detected in >= this many cells
spls_ncomp   <- 6; spls_prop <- 1/10              # sPLS-DA components; fraction of genes kept per component
aucell_genes <- "sct"                             # "sct": filtered genes kept by the SCT model of AS_SCT_PCA_F (previous);
# "filtered": all filtered genes (same set as UCell)
seed         <- 123                               # set before sPLS-DA; AUCell's random tie-breaking follows
assay_version <- "v3"                             # per-cell-type object; v3 as in the previous object
n_cores      <- 16                                # UCell
run_stage1   <- TRUE                              # FALSE: reuse the filtered IEG CSVs from a previous run
scores_to_run <- NULL                             # NULL = all 7 scores, written as new files. A subset, e.g.
# scores_to_run <- "AS_SCT_PCA_all"               # only the steps these scores need are run, and their columns are
#   merged into the existing activity_scores_*, activity_info and activity_loadings files of res_dir (other columns
#   kept as they are; files from v2 get the v3 names AS_PCA_F / AS_SCT_PCA_F). The cells must be those of that run.
out_dir      <- file.path(fpath_out_new,"Analysis/Activity_score")

IEGs_list <- list(
  rPRG_T                       = IEGs.Tyssowski_1,
  rPRG_H                       = IEGs.Hrvatin_1,
  IEG_Kim                      = IEGs.Kim,
  rPRG_T_dPRG_T                = union(IEGs.Tyssowski_1, IEGs.Tyssowski_2),
  rPRG_T_rPRG_H                = union(IEGs.Tyssowski_1, IEGs.Hrvatin_1),
  rPRG_T_rPRG_H_dPRG_T         = Reduce(union, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Tyssowski_2)),
  rPRG_T_rPRG_H_IEG_Kim        = Reduce(union, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Kim)),
  rPRG_T_rPRG_H_dPRG_T_IEG_Kim = Reduce(union, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Tyssowski_2, IEGs.Kim)))
# IEGs_list <- list(
#   rPRG_T_rPRG_H                = union(IEGs.Tyssowski_1, IEGs.Hrvatin_1),
#   rPRG_T_rPRG_H_IEG_Kim        = Reduce(union, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Kim)))
major_IEGs <- Reduce(intersect, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Kim))   # reference for the activity axis

# Checks
missing_cols <- setdiff(c(type_col, cond_col, regress_vars, sct_regress), colnames(obj@meta.data))
if (length(missing_cols) > 0) stop("Not in meta.data: ", paste(missing_cols, collapse = ", "))
if (!aucell_genes %in% c("sct", "filtered")) stop("aucell_genes must be \"sct\" or \"filtered\"")
n_per_type <- table(obj@meta.data[[type_col]])
skipped    <- setdiff(cell_types, names(n_per_type)[n_per_type >= min_cells_type])
if (length(skipped) > 0) message("Skipping ", length(skipped), " cell types with < ", min_cells_type,
                                 " cells (or absent): ", paste(head(skipped, 10), collapse = ", "))
cell_types <- setdiff(cell_types, skipped)
if (length(cell_types) == 0) stop("No cell types with >= ", min_cells_type, " cells in ", type_col)

safe_name <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)
res_dir   <- file.path(out_dir, type_tag)
filt_file <- function(gs, ct) file.path(res_dir, "IEG_filtered", gs, paste0("IEG_filtered_", safe_name(ct), ".csv"))   # per run, next to its scores
if(!file.exists(res_dir)) dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
for (gs in names(IEGs_list)) dir.create(file.path(res_dir, "IEG_filtered", gs), recursive = TRUE, showWarnings = FALSE)
# for (gs in names(IEGs_list)) dir.create(file.path(out_dir, "IEG_filtered", gs), recursive = TRUE, showWarnings = FALSE)

################################################################################################################
# Helpers

# Summed scaled expression of the reference genes (NULL if none are present)
ref_score <- function(mat, genes) {
  g <- intersect(genes, rownames(mat))
  if (length(g) == 0) return(NULL)
  colSums(mat[g, , drop = FALSE])
}

# Component most correlated with the reference, oriented so that higher = more active
pick_axis <- function(emb, ref) {
  r <- suppressWarnings(as.vector(cor(emb, ref)))
  if (all(is.na(r))) return(NULL)
  i <- which.max(abs(r))
  list(index = i, cor = r[i], sign = sign(r[i]), score = sign(r[i]) * emb[, i])
}

run_pca <- function(x, features, assay) {
  x   <- suppressWarnings(   # irlba warns that small gene sets need a large share of the singular values
    RunPCA(x, assay = assay, features = features, npcs = min(npcs, length(features) - 1),
           approx = pca_approx, verbose = FALSE))
  red <- x[["pca"]]
  list(x = x, emb = Embeddings(red), load = Loadings(red),
       var_exp = red@stdev^2 / red@misc$total.variance * 100)
}

# PCA + axis choice on a feature set; returns NULL when it cannot be computed
pca_axis <- function(x, scale_mat, features, assay) {
  features <- intersect(features, rownames(scale_mat))
  ref      <- ref_score(scale_mat, intersect(major_IEGs, features))
  if (length(features) < 3 || is.null(ref)) return(NULL)
  pca <- run_pca(x, features, assay)
  ax  <- pick_axis(pca$emb, ref[rownames(pca$emb)])
  if (is.null(ax)) return(NULL)
  c(pca, ax, list(ref = ref, var = pca$var_exp[ax$index],
                  loading = ax$sign * pca$load[, ax$index]))
}

# SCT residuals of the given genes, with sct_regress regressed out (as SCTransform's
# vars.to.regress does: linear model per gene, centered, not scaled, no clipping)
sct_residuals <- function(x, genes) {
  x <- SCTransform(x, assay = "RNA", new.assay.name = "SCT", residual.features = genes, verbose = FALSE)
  s <- GetAssayData(x, assay = "SCT", layer = "scale.data")
  if (length(sct_regress) > 0) {
    s <- ScaleData(s, vars.to.regress = sct_regress, latent.data = x@meta.data[colnames(s), sct_regress, drop = FALSE],
                   do.scale = FALSE, do.center = TRUE, scale.max = Inf, verbose = FALSE)
    x <- SetAssayData(x, assay = "SCT", layer = "scale.data", new.data = s)
  }
  list(x = x, scale = s)
}

# Counts (genes x cells) of the given cells, joined across split layers. Each layer is
# read with LayerData(cells = ...), which keeps matrix shape; subset() + JoinLayers()
# fail ("incorrect number of dimensions") when a layer holds a single cell.
counts_for_cells <- function(obj, cells, assay = "RNA") {
  a <- obj[[assay]]
  if (!inherits(a, "Assay5")) return(GetAssayData(obj, assay = assay, layer = "counts")[, cells, drop = FALSE])
  feats  <- rownames(a)
  pieces <- list()
  for (l in SeuratObject::Layers(a, search = "counts")) {
    use <- intersect(SeuratObject::Cells(a, layer = l), cells)
    if (length(use) == 0) next
    m <- as(LayerData(a, layer = l, cells = use), "CsparseMatrix")
    if (!identical(rownames(m), feats)) {                # layer holds a subset of the features
      s <- Matrix::summary(m)
      m <- Matrix::sparseMatrix(i = match(rownames(m), feats)[s$i], j = s$j, x = s$x,
                                dims = c(length(feats), ncol(m)), dimnames = list(feats, colnames(m)))
    }
    pieces[[length(pieces) + 1]] <- m
  }
  do.call(cbind, pieces)[, cells, drop = FALSE]
}

loadings_df <- function(ct, gs, method, v) {
  if (length(v) == 0) return(NULL)
  data.frame(cell_type = ct, gene_set = gs, method = method, gene = names(v), loading = unname(v))
}

################################################################################################################
# Main loop: one pass per cell type, all gene sets inside
score_cols <- c("AS_PCA_all", "AS_SCT_PCA_all", "AS_PCA_F", "AS_SCT_PCA_F", "AS_SCT_sPLS", "AS_AUCell", "AS_UCell")
if (is.null(scores_to_run)) scores_to_run <- score_cols
bad <- setdiff(scores_to_run, score_cols)
if (length(bad) > 0) stop("Unknown scores_to_run: ", paste(bad, collapse = ", "), " (use ", paste(score_cols, collapse = ", "), ")")
subset_run <- !all(score_cols %in% scores_to_run)      # TRUE: merge the selected scores into the existing files
# Steps each score needs. AUCell's random tie-breaking follows the sPLS-DA fit, so AUCell alone also runs the
# filtered SCT and sPLS-DA steps: every score gets exactly the values of a full run.
need          <- function(s) any(s %in% scores_to_run)
need_filtered <- need(c("AS_PCA_F", "AS_SCT_PCA_F", "AS_SCT_sPLS", "AS_AUCell", "AS_UCell"))   # JackStraw-filtered IEGs
need_st1      <- need("AS_PCA_all") || (need_filtered && run_stage1)                          # stage-1 PCA
need_sct_F    <- need(c("AS_SCT_PCA_F", "AS_SCT_sPLS", "AS_AUCell"))
need_spls     <- need(c("AS_SCT_sPLS", "AS_AUCell"))
if (subset_run) {
  message("Computing ", paste(scores_to_run, collapse = ", "), " only; merged into the existing files in ", res_dir)
  # The cells of every cell type already in the existing files must be the same (checked now, before the long
  # loop); cell types not in a file (e.g. failed in the run that wrote it) are added to it
  want <- data.frame(cell = colnames(obj), cell_type = as.character(obj@meta.data[[type_col]]))
  want <- want[want$cell_type %in% cell_types, ]
  for (gs in names(IEGs_list)) {
    f <- file.path(res_dir, paste0("activity_scores_", gs, ".csv"))
    if (!file.exists(f)) next
    have  <- read.csv(f, stringsAsFactors = FALSE)[, c("cell", "cell_type")]
    m     <- match(want$cell, have$cell)
    known <- want$cell_type %in% have$cell_type
    bad   <- known & (is.na(m) | have$cell_type[m] != want$cell_type)
    if (any(bad, na.rm = TRUE)) {
      stop(gs, ": ", sum(bad, na.rm = TRUE), " cells of cell types in ", f, " are not in it or have another cell type there ",
           "(another object, metadata or st.df.act than the run that wrote it?); run all scores (scores_to_run <- NULL) ",
           "or use the data of that run")
    }
    if (any(!known)) message("  ", gs, ": ", length(unique(want$cell_type[!known])), " cell types are not in ", basename(f), " yet and will be added")
  }
}
scores <- setNames(vector("list", length(IEGs_list)), names(IEGs_list))
info   <- list()
loads  <- list()

for (ct in cell_types) {
  message("# ", ct)
  err_calls <- NULL
  info_ct <- list(); loads_ct <- list()                 # kept only if the cell type succeeds
  res_ct <- tryCatch(withCallingHandlers({
    # A fresh object with only this cell type's counts and meta.data (no split layers,
    # stored scale.data or reductions from the full object)
    cells_ct <- colnames(obj)[obj@meta.data[[type_col]] %in% ct]
    op <- options(Seurat.object.assay.version = assay_version)
    x  <- CreateSeuratObject(counts_for_cells(obj, cells_ct), meta.data = obj@meta.data[cells_ct, , drop = FALSE])
    options(op)
    x <- NormalizeData(x, verbose = FALSE)
    counts <- LayerData(x, assay = "RNA", layer = "counts")
    cond   <- factor(x@meta.data[[cond_col]])
    
    # Scale every expressed IEG once (per gene, so identical to scaling each set separately).
    # Genes stay in the object's row order: JackStraw picks the genes it permutes by position.
    all_IEGs  <- intersect(rownames(x), Reduce(union, IEGs_list))
    expressed <- all_IEGs[Matrix::rowSums(counts[all_IEGs, , drop = FALSE] > 0) >= min_cells_gene]
    x <- ScaleData(x, features = expressed, vars.to.regress = regress_vars, verbose = FALSE)
    scale_rna <- LayerData(x, assay = "RNA", layer = "scale.data")
    
    # Stage 1: activity axis on all expressed IEGs of each set, JackStraw-filtered IEGs
    st1 <- list(); filtered <- list()
    for (gs in names(IEGs_list)) {
      genes_gs <- intersect(expressed, IEGs_list[[gs]])
      st1[[gs]] <- if (need_st1) pca_axis(x, scale_rna, genes_gs, "RNA")   # NULL when no selected score needs it
      if (!need_filtered) { filtered[[gs]] <- character(0); next }       # no selected score uses the filtered IEGs
      if (run_stage1) {
        if (is.null(st1[[gs]])) {
          filtered[[gs]] <- character(0)
        } else {
          # JackStraw is deterministic (each replicate sets its own seed)
          xj <- suppressWarnings(   # irlba warns that small gene sets need many PCs
            JackStraw(st1[[gs]]$x, reduction = "pca", dims = ncol(st1[[gs]]$emb),
                      num.replicate = js_reps, prop.freq = js_prop, verbose = FALSE))
          pv <- JS(xj[["pca"]], slot = "empirical")
          filtered[[gs]] <- sort(rownames(pv)[pv[, st1[[gs]]$index] < js_p])
        }
        write.csv(data.frame(gene = filtered[[gs]]), filt_file(gs, ct), row.names = FALSE)
      } else {
        if (!file.exists(filt_file(gs, ct))) stop("No stage-1 file: ", filt_file(gs, ct))
        filtered[[gs]] <- intersect(read.csv(filt_file(gs, ct))$gene, expressed)
      }
    }
    
    # UCell for all sets at once (deterministic; counts are the same for every set)
    sigs  <- filtered[lengths(filtered) > 0]
    ucell <- if (need("AS_UCell") && length(sigs) > 0) UCell::ScoreSignatures_UCell(matrix = counts, features = sigs, ncores = n_cores)
    
    # Stage 2 per gene set
    out <- list()
    for (gs in names(IEGs_list)) {
      g  <- filtered[[gs]]
      sc <- matrix(NA_real_, ncol(x), length(score_cols), dimnames = list(colnames(x), score_cols))
      row <- list(cell_type = ct, gene_set = gs, n_cells = ncol(x),
                  n_genes_set = length(intersect(IEGs_list[[gs]], rownames(counts))),
                  n_genes_expressed = length(intersect(IEGs_list[[gs]], expressed)),
                  n_genes_filtered = length(g))
      loads_gs <- list()                                 # kept only if this gene set succeeds
      row_err <- tryCatch({
        a1 <- st1[[gs]]
        if (!is.null(a1)) {
          sc[, "AS_PCA_all"] <- a1$score
          row[c("pc_all", "var_exp_all", "cor_all")] <- list(a1$index, a1$var, a1$cor)
          loads_gs[[length(loads_gs) + 1]] <- loadings_df(ct, gs, "PCA_all", a1$loading)
        }

        # SCT residuals of all expressed IEGs of the set (no JackStraw filter), then PCA (new in v3).
        # Computed before the filtered-gene SCT below, which resets the seed, so the v2 scores
        # (and AUCell's random tie-breaking) stay the same as in v2.
        a0 <- NULL
        genes_all <- intersect(expressed, IEGs_list[[gs]])
        set.seed(seed)
        if (need("AS_SCT_PCA_all") && length(genes_all) >= 3) {
          sct_all <- sct_residuals(x, genes_all)
          row$n_genes_SCT_all <- nrow(sct_all$scale)      # expressed genes kept by the SCT model
          a0 <- pca_axis(sct_all$x, sct_all$scale, genes_all, "SCT")
          if (!is.null(a0)) {
            sc[, "AS_SCT_PCA_all"] <- a0$score
            row[c("pc_SCT_all", "var_exp_SCT_all", "cor_SCT_all")] <- list(a0$index, a0$var, a0$cor)
            loads_gs[[length(loads_gs) + 1]] <- loadings_df(ct, gs, "PCA_SCT_all", a0$loading)
          }
          rm(sct_all)
        }

        a2 <- if (need("AS_PCA_F")) pca_axis(x, scale_rna, g, "RNA")
        if (!is.null(a2)) {
          sc[, "AS_PCA_F"] <- a2$score
          row[c("pc_F", "var_exp_F", "cor_F")] <- list(a2$index, a2$var, a2$cor)
          loads_gs[[length(loads_gs) + 1]] <- loadings_df(ct, gs, "PCA_F", a2$loading)
        }

        # SCT residuals of this set's filtered genes (under vst v2 the residual variance floor
        # depends on the genes passed, so residuals are computed per set)
        a3 <- NULL; sct_genes <- character(0)
        set.seed(seed)
        if (need_sct_F && length(g) >= 3) {
          sct <- sct_residuals(x, g)
          sct_genes <- rownames(sct$scale)               # filtered genes kept by the SCT model
          row$n_genes_SCT_F <- length(sct_genes)
          a3 <- pca_axis(sct$x, sct$scale, g, "SCT")
          if (!is.null(a3)) {
            sc[, "AS_SCT_PCA_F"] <- a3$score
            row[c("pc_SCT_F", "var_exp_SCT_F", "cor_SCT_F")] <- list(a3$index, a3$var, a3$cor)
            loads_gs[[length(loads_gs) + 1]] <- loadings_df(ct, gs, "PCA_SCT_F", a3$loading)
            
            # sPLS-DA with the condition as outcome (same settings as plsmod's predictor_prop)
            if (need_spls && nlevels(droplevels(cond)) >= 2) {
              X     <- t(sct$scale)
              ncomp <- min(spls_ncomp, ncol(X))
              keepX <- rep(max(1, ceiling(spls_prop * ncol(X))), ncomp)
              set.seed(seed)
              fit <- withCallingHandlers(   # mixOmics warns about constant columns in its plotting correlations
                mixOmics::splsda(X, droplevels(cond), ncomp = ncomp, keepX = keepX),
                warning = function(w) if (grepl("standard deviation is zero", conditionMessage(w))) invokeRestart("muffleWarning"))
              a4  <- pick_axis(fit$variates$X, a3$ref[rownames(X)])
              if (!is.null(a4)) {
                sc[, "AS_SCT_sPLS"] <- a4$score
                row[c("comp_sPLS", "cor_sPLS")] <- list(a4$index, a4$cor)
                ld <- a4$sign * fit$loadings$X[, a4$index]
                loads_gs[[length(loads_gs) + 1]] <- loadings_df(ct, gs, "sPLS", sort(ld[ld != 0], decreasing = TRUE))
              }
            }
          }
        }
        
        # AUCell, ranked here (after the sPLS-DA fit) so that its random tie-breaking follows
        # the same random-number sequence as the previous code
        g_auc <- g
        if (aucell_genes == "sct") {                     # previous: the genes of the SCT PCA (AS_SCT_PCA_F)
          if (!is.null(a3)) g_auc <- rownames(a3$load) else if (length(sct_genes) > 0) g_auc <- sct_genes
        }
        if (need("AS_AUCell") && length(g_auc) > 0) {
          auc <- AUCell::AUCell_run(counts, list(IEGs = g_auc))
          sc[, "AS_AUCell"] <- as.numeric(AUCell::getAUC(auc)["IEGs", colnames(x)])
          row$n_genes_AUCell <- length(g_auc)
        }
        if (need("AS_UCell") && length(g) > 0) sc[, "AS_UCell"] <- ucell[colnames(x), paste0(gs, "_UCell")]
        NULL
      }, error = function(e) conditionMessage(e))
      if (is.null(row_err)) {
        loads_ct <- c(loads_ct, loads_gs)
      } else {
        sc[] <- NA_real_                                 # no partial scores for a failed set
        row$error <- row_err; message("  ", gs, " failed: ", row_err)
      }
      info_ct[[length(info_ct) + 1]] <- as.data.frame(row)
      out[[gs]] <- data.frame(cell = colnames(x), cell_type = ct, condition = as.character(cond), sc,
                              row.names = NULL)
    }
    out
  }, error = function(e) err_calls <<- sys.calls()),             # record the call stack at the error
  error = function(e) {
    calls <- vapply(err_calls, function(cl) paste(deparse(cl, nlines = 1L), collapse = ""), "")
    calls <- calls[!grepl("^(tryCatch|tryCatchList|tryCatchOne|doTryCatch|withCallingHandlers|withVisible|eval|source|stop|\\.handleSimpleError|h\\(|value\\[\\[)", calls)]
    calls <- substr(tail(calls, 6), 1, 120)
    message("  failed: ", conditionMessage(e), "\n  in: ", paste(calls, collapse = "\n      -> "))
    info_ct <<- list(data.frame(cell_type = ct, gene_set = NA, error = conditionMessage(e),
                                where = paste(calls, collapse = " -> ")))
    loads_ct <<- list()
    NULL
  })
  info  <- c(info, info_ct)
  loads <- c(loads, loads_ct)
  if (!is.null(res_ct)) for (gs in names(res_ct)) scores[[gs]][[ct]] <- res_ct[[gs]]
}

################################################################################################################
# Outputs
if (!subset_run) {
  for (gs in names(scores)) {
    if (length(scores[[gs]]) == 0) next
    write.csv(dplyr::bind_rows(scores[[gs]]), file.path(res_dir, paste0("activity_scores_", gs, ".csv")), row.names = FALSE)
  }
  info  <- dplyr::bind_rows(info)
  if (!"n_genes_filtered" %in% names(info)) {   # every cell type failed
    write.csv(info, file.path(res_dir, "activity_info.csv"), row.names = FALSE)
    stop("Every cell type failed (first error: ", info$error[1], "); see activity_info.csv")
  }
  loads <- dplyr::bind_rows(loads)
  write.csv(info,  file.path(res_dir, "activity_info.csv"),     row.names = FALSE)
  write.csv(loads, file.path(res_dir, "activity_loadings.csv"), row.names = FALSE)
  num_GOI <- with(info[!is.na(info$gene_set), ], tapply(n_genes_filtered, list(cell_type, gene_set), sum))
  num_GOI <- num_GOI[, intersect(names(IEGs_list), colnames(num_GOI)), drop = FALSE]
  write.csv(num_GOI, file.path(res_dir, "IEG_filtered", "num_GOI_all.csv"))
  if ("error" %in% names(info) && any(!is.na(info$error))) {
    message(sum(!is.na(info$error)), " cell type / gene set combinations failed; see the error column of activity_info.csv")
  }
  message("Done: ", length(unique(info$cell_type)), " cell types; results in ", res_dir)
} else {
  # Subset run (scores_to_run): merge the selected scores into the existing files of res_dir. A cell type x gene
  # set that failed now keeps its old values; the other columns of the files are kept as they are.
  info <- dplyr::bind_rows(info)
  if (!"error" %in% names(info)) info$error <- NA_character_
  ok     <- !is.na(info$gene_set) & is.na(info$error)          # cell type x gene set computed now
  ok_key <- paste(info$cell_type, info$gene_set)[ok]
  v2_names <- c(AS_noSCT_PCA = "AS_PCA_F", AS_SCT_PCA = "AS_SCT_PCA_F", pc_noSCT = "pc_F", var_exp_noSCT = "var_exp_F",
                cor_noSCT = "cor_F", n_genes_SCT = "n_genes_SCT_F", pc_SCT = "pc_SCT_F", var_exp_SCT = "var_exp_SCT_F",
                cor_SCT = "cor_SCT_F", PCA_noSCT = "PCA_F", PCA_SCT = "PCA_SCT_F")   # v2 columns and loading methods
  rename_v2 <- function(v) { for (o in names(v2_names)) if (o %in% v && !(v2_names[[o]] %in% v)) v[v == o] <- v2_names[[o]]; v }
  info_cols <- list(AS_PCA_all = c("pc_all", "var_exp_all", "cor_all"),
                    AS_SCT_PCA_all = c("n_genes_SCT_all", "pc_SCT_all", "var_exp_SCT_all", "cor_SCT_all"),
                    AS_PCA_F = c("pc_F", "var_exp_F", "cor_F"), AS_SCT_PCA_F = c("n_genes_SCT_F", "pc_SCT_F", "var_exp_SCT_F", "cor_SCT_F"),
                    AS_SCT_sPLS = c("comp_sPLS", "cor_sPLS"), AS_AUCell = "n_genes_AUCell", AS_UCell = character(0))
  load_methods <- c(AS_PCA_all = "PCA_all", AS_SCT_PCA_all = "PCA_SCT_all", AS_PCA_F = "PCA_F",
                    AS_SCT_PCA_F = "PCA_SCT_F", AS_SCT_sPLS = "sPLS")
  ids <- c("cell", "cell_type", "condition")

  # Scores, matched by cell
  for (gs in names(IEGs_list)) {
    f   <- file.path(res_dir, paste0("activity_scores_", gs, ".csv"))
    new <- dplyr::bind_rows(scores[[gs]])
    if (nrow(new) == 0) { message("  ", gs, ": no cell type computed; ", basename(f), " not changed"); next }
    upd <- paste(new$cell_type, gs) %in% ok_key
    if (!file.exists(f)) {
      message("  ", basename(f), " not found; writing the selected scores only")
      new[!upd, scores_to_run] <- NA
      write.csv(new[, c(ids, scores_to_run)], f, row.names = FALSE); next
    }
    old <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
    names(old) <- rename_v2(names(old))
    if (!all(ids %in% names(old))) stop(f, " has no columns ", paste(ids, collapse = ", "))
    m   <- match(new$cell, old$cell)
    add <- is.na(m) & !(new$cell_type %in% old$cell_type)      # cell types not in the file yet
    if (any(is.na(m) & !add)) stop(gs, ": ", sum(is.na(m) & !add), " cells scored now are not in ", f, " (other cells than ",
                                   "the run that wrote it?); run all scores (scores_to_run <- NULL) or use the cells of that run")
    if (any(old$cell_type[m[!add]] != new$cell_type[!add])) stop(gs, ": cells have other cell types than in ", f)
    if (any(add)) { old <- dplyr::bind_rows(old, new[add, ids, drop = FALSE]); m <- match(new$cell, old$cell) }
    for (sc_name in scores_to_run) {
      if (!sc_name %in% names(old)) old[[sc_name]] <- NA_real_
      old[[sc_name]][m[upd]] <- new[[sc_name]][upd]
    }
    old <- old[, c(ids, intersect(score_cols, names(old)), setdiff(names(old), c(ids, score_cols))), drop = FALSE]
    write.csv(old, f, row.names = FALSE)
    message("  ", basename(f), ": ", paste(scores_to_run, collapse = ", "), " written for ", sum(upd), " of ", nrow(old), " cells")
  }

  # activity_info: the columns of the selected scores, per cell type x gene set
  fi   <- file.path(res_dir, "activity_info.csv")
  cols <- c("n_cells", "n_genes_set", "n_genes_expressed", if (need_filtered) "n_genes_filtered", unlist(info_cols[scores_to_run]))
  ni   <- info[ok, , drop = FALSE]
  oi   <- if (file.exists(fi)) read.csv(fi, check.names = FALSE, stringsAsFactors = FALSE) else ni[0, c("cell_type", "gene_set")]
  names(oi) <- rename_v2(names(oi))
  k <- match(paste(ni$cell_type, ni$gene_set), paste(oi$cell_type, oi$gene_set))
  if (anyNA(k)) {                                      # cell type x gene set not in the file yet
    oi <- dplyr::bind_rows(oi, ni[is.na(k), c("cell_type", "gene_set"), drop = FALSE])
    k  <- match(paste(ni$cell_type, ni$gene_set), paste(oi$cell_type, oi$gene_set))
  }
  for (cc in cols) {
    if (!cc %in% names(oi)) oi[[cc]] <- NA
    oi[[cc]][k] <- if (cc %in% names(ni)) ni[[cc]] else NA
  }
  write.csv(oi, fi, row.names = FALSE)
  if (need_filtered && "n_genes_filtered" %in% names(oi)) {
    num_GOI <- with(oi[!is.na(oi$gene_set), ], tapply(n_genes_filtered, list(cell_type, gene_set), sum))
    num_GOI <- num_GOI[, intersect(names(IEGs_list), colnames(num_GOI)), drop = FALSE]
    write.csv(num_GOI, file.path(res_dir, "IEG_filtered", "num_GOI_all.csv"))
  }

  # activity_loadings: the rows of the selected scores' methods
  fl   <- file.path(res_dir, "activity_loadings.csv")
  meth <- unname(load_methods[intersect(names(load_methods), scores_to_run)])
  if (length(meth) > 0) {
    nl <- dplyr::bind_rows(loads)
    if (nrow(nl) > 0) nl <- nl[nl$method %in% meth, , drop = FALSE]
    ol <- if (file.exists(fl)) read.csv(fl, check.names = FALSE, stringsAsFactors = FALSE) else NULL
    if (!is.null(ol)) {
      ol$method <- rename_v2(ol$method)
      ol <- ol[!(ol$method %in% meth & paste(ol$cell_type, ol$gene_set) %in% ok_key), , drop = FALSE]
    }
    write.csv(dplyr::bind_rows(ol, nl), fl, row.names = FALSE)
  } else if (file.exists(fl)) {                        # only the method names of v2 files are updated
    ol <- read.csv(fl, check.names = FALSE, stringsAsFactors = FALSE); ol$method <- rename_v2(ol$method)
    write.csv(ol, fl, row.names = FALSE)
  }

  if (any(!ok)) {
    fe <- file.path(res_dir, "activity_info_update_errors.csv")
    write.csv(info[!ok, intersect(c("cell_type", "gene_set", "error", "where"), names(info)), drop = FALSE], fe, row.names = FALSE)
    message(sum(!ok), " cell type / gene set combinations failed now (old values kept); see ", fe)
  }
  message("Done: ", paste(scores_to_run, collapse = ", "), " for ", length(unique(info$cell_type[ok])), " cell types; merged into ", res_dir)
}

