# Activity score (AS_PCA_all) from random subsets of the genes of one IEG set.
#
# Tests how sensitive the activity score is to the composition of the gene set, with every other choice held
# fixed (Reviewer comment 2). Per cell type, exactly as AS_PCA_all in Step_6_AS_benchmarking_v3.R:
#   the cells of the cell type, NormalizeData, ScaleData of the expressed genes (regress_vars regressed),
#   RunPCA on the expressed genes of the set, and the activity axis = the PC most correlated with the summed
#   scaled expression of the major IEGs, sign-flipped so that higher = more active.
# A draw is a random subset of the set's genes (those in the object), drawn once and used for every cell type,
# so each draw is an alternative gene set. In each cell type the PCA uses the draw's genes expressed there.
#   ref_genes   "full":   the axis reference is the major IEGs of the full set in every draw, so only the genes
#                         entering the PCA change (default);
#               "subset": the major IEGs in the draw (the v3 rule applied to the subset; a draw without them
#                         gives no score in that cell type)
#   keep_major  TRUE: draws are taken from the other genes and the major IEGs are always kept
# The "full" column is AS_PCA_all of the full set; it is compared with the score file of the benchmark run
# (<out_dir>/<type_tag>/activity_scores_<gene_set>.csv) when that file exists.
#
# Run after defining fpath_out_new and the IEG vectors (IEGs.Tyssowski_1, IEGs.Tyssowski_2, IEGs.Hrvatin_1,
# IEGs.Kim), as for Step_6_AS_benchmarking_v3.R.
#
# Outputs, in <out_dir>/<type_tag>_subsample_<gene_set>/:
#   activity_scores_wide.csv  cell, cell_type, condition, full, f50_d01, f50_d02, ...: the score of the full set
#                             and of every draw (empty = not computed)
#   subsample_genes.csv       draw, fraction, n_genes, genes (";"-separated)
#   subsample_info.csv        per cell type x draw: genes used, PC, % variance, correlation with the reference
#                             and with the full-set score, error
#   subsample_settings.csv    the settings
#   full_vs_benchmark.csv     the full-set score compared with the benchmark run's file (if found)
# AS_subsample_support.m (AS_v2) reads this folder and compares the calls of the draws with those of the full set.

dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
load_object <- TRUE                                # FALSE: use the Neuron_scVI.HY_EA already in memory
if (load_object) load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_scVI.HY_EA_",fname_post,".rda"))
obj <- Neuron_scVI.HY_EA

st.df.act <- read.csv(paste0(fpath_out_new,"/Data/csv/cell_type_info/",fname_post,"/st.df.act_rf.csv"), header = TRUE)
st.df.act$X <- NULL

################################################################################################################
# Settings
gs_sub       <- "rPRG_T_rPRG_H_dPRG_T"            # IEG set to subsample (IEG-6)
fractions    <- c(0.5, 0.7, 0.9)                   # share of the set's genes kept in a draw
n_draws      <- 20                                 # draws per fraction
seed_sub     <- 2026                               # random draws
ref_genes    <- "full"                             # "full" | "subset" (see above)
keep_major   <- FALSE                              # TRUE: always keep the major IEGs
type_tag     <- paste0("st_rf_", fname_post)       # the benchmark run whose AS_PCA_all the full set must reproduce
type_col     <- "rf_AIT21_supertype_id_label"      # as in Step_6_AS_benchmarking_v3.R from here on
cell_types   <- st.df.act$supertype_id_label
cond_col     <- "Exp_condition_F"
regress_vars <- c("nCount_RNA", "percent.mt")
npcs         <- 15
pca_approx   <- TRUE
min_cells_type <- 50
min_cells_gene <- 1
assay_version <- "v3"
out_dir      <- file.path(fpath_out_new,"Analysis/Activity_score")

IEGs_all <- list(
  rPRG_T                       = IEGs.Tyssowski_1,
  rPRG_H                       = IEGs.Hrvatin_1,
  IEG_Kim                      = IEGs.Kim,
  rPRG_T_dPRG_T                = union(IEGs.Tyssowski_1, IEGs.Tyssowski_2),
  rPRG_T_rPRG_H                = union(IEGs.Tyssowski_1, IEGs.Hrvatin_1),
  rPRG_T_rPRG_H_dPRG_T         = Reduce(union, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Tyssowski_2)),
  rPRG_T_rPRG_H_IEG_Kim        = Reduce(union, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Kim)),
  rPRG_T_rPRG_H_dPRG_T_IEG_Kim = Reduce(union, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Tyssowski_2, IEGs.Kim)))
major_IEGs <- Reduce(intersect, list(IEGs.Tyssowski_1, IEGs.Hrvatin_1, IEGs.Kim))   # reference for the activity axis

# Checks
if (!gs_sub %in% names(IEGs_all)) stop("gs_sub must be one of ", paste(names(IEGs_all), collapse = ", "))
if (!ref_genes %in% c("full", "subset")) stop("ref_genes must be \"full\" or \"subset\"")
if (any(fractions <= 0 | fractions >= 1)) stop("fractions must be in (0, 1)")
missing_cols <- setdiff(c(type_col, cond_col, regress_vars), colnames(obj@meta.data))
if (length(missing_cols) > 0) stop("Not in meta.data: ", paste(missing_cols, collapse = ", "))
n_per_type <- table(obj@meta.data[[type_col]])
skipped    <- setdiff(cell_types, names(n_per_type)[n_per_type >= min_cells_type])
if (length(skipped) > 0) message("Skipping ", length(skipped), " cell types with < ", min_cells_type,
                                 " cells (or absent): ", paste(head(skipped, 10), collapse = ", "))
cell_types <- setdiff(cell_types, skipped)
if (length(cell_types) == 0) stop("No cell types with >= ", min_cells_type, " cells in ", type_col)

res_dir <- file.path(out_dir, paste0(type_tag, "_subsample_", gs_sub))
if (!file.exists(res_dir)) dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################################################
# Helpers (as in Step_6_AS_benchmarking_v3.R)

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
  list(emb = Embeddings(red), var_exp = red@stdev^2 / red@misc$total.variance * 100)
}

# PCA + axis choice on a feature set, with a given reference; NULL when it cannot be computed
pca_axis_ref <- function(x, features, ref) {
  if (length(features) < 3 || is.null(ref)) return(NULL)
  pca <- run_pca(x, features, "RNA")
  ax  <- pick_axis(pca$emb, ref[rownames(pca$emb)])
  if (is.null(ax)) return(NULL)
  c(ax, list(var = pca$var_exp[ax$index]))
}

# Counts (genes x cells) of the given cells, joined across split layers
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

################################################################################################################
# Draws: random subsets of the set's genes in the object, the same for every cell type
genes_set <- intersect(rownames(obj), IEGs_all[[gs_sub]])           # object row order
major_set <- intersect(genes_set, major_IEGs)
if (length(major_set) == 0) stop("None of the major IEGs is in ", gs_sub, " (in the object)")
pool <- if (keep_major) setdiff(genes_set, major_set) else genes_set
set.seed(seed_sub)
draws <- list(); draw_frac <- c()
for (f in fractions) {
  for (b in seq_len(n_draws)) {
    g <- sample(pool, max(3, round(f * length(pool))))
    if (keep_major) g <- union(g, major_set)
    d <- sprintf("f%d_d%02d", round(100 * f), b)
    if (d %in% names(draws)) stop("Two fractions give the same draw name ", d, "; use fractions that differ by >= 0.01")
    draws[[d]] <- genes_set[genes_set %in% g]                     # object row order, as for the full set
    draw_frac[d] <- f
  }
}
write.csv(data.frame(draw = names(draws), fraction = unname(draw_frac[names(draws)]), n_genes = lengths(draws),
                     genes = vapply(draws, paste, "", collapse = ";"), row.names = NULL),
          file.path(res_dir, "subsample_genes.csv"), row.names = FALSE)
message(gs_sub, ": ", length(genes_set), " genes in the object (", length(major_set), " major IEGs); ",
        length(draws), " draws of ", paste0(round(100 * fractions), "%", collapse = ", "))

################################################################################################################
# Main loop: one pass per cell type, the full set and every draw inside
cols   <- c("full", names(draws))
scores <- list(); info <- list()

for (ct in cell_types) {
  message("# ", ct)
  res_ct <- tryCatch({
    # A fresh object with only this cell type's counts and meta.data
    cells_ct <- colnames(obj)[obj@meta.data[[type_col]] %in% ct]
    op <- options(Seurat.object.assay.version = assay_version)
    x  <- CreateSeuratObject(counts_for_cells(obj, cells_ct), meta.data = obj@meta.data[cells_ct, , drop = FALSE])
    options(op)
    x <- NormalizeData(x, verbose = FALSE)
    counts <- LayerData(x, assay = "RNA", layer = "counts")
    cond   <- as.character(x@meta.data[[cond_col]])

    # The set's expressed genes, in the object's row order; scaled per gene, so as in the benchmark run
    genes_ct  <- intersect(rownames(x), genes_set)
    expressed <- genes_ct[Matrix::rowSums(counts[genes_ct, , drop = FALSE] > 0) >= min_cells_gene]
    x <- ScaleData(x, features = expressed, vars.to.regress = regress_vars, verbose = FALSE)
    scale_rna <- LayerData(x, assay = "RNA", layer = "scale.data")
    ref_full  <- ref_score(scale_rna, intersect(major_IEGs, expressed))

    sc   <- matrix(NA_real_, ncol(x), length(cols), dimnames = list(colnames(x), cols))
    rows <- vector("list", length(cols))
    for (j in seq_along(cols)) {
      d     <- cols[j]
      feats <- if (d == "full") expressed else intersect(expressed, draws[[d]])
      ref   <- if (d == "full" || ref_genes == "full") ref_full else ref_score(scale_rna, intersect(major_IEGs, feats))
      row   <- list(cell_type = ct, draw = d, fraction = if (d == "full") 1 else unname(draw_frac[d]),
                    n_genes_expressed = length(expressed), n_genes_used = length(feats))
      err <- tryCatch({
        a <- pca_axis_ref(x, feats, ref)
        if (!is.null(a)) {
          sc[, d] <- a$score
          row[c("pc", "var_exp", "cor_ref")] <- list(a$index, a$var, a$cor)
        }
        NULL
      }, error = function(e) conditionMessage(e))
      if (!is.null(err)) { sc[, d] <- NA_real_; row$error <- err; message("  ", d, " failed: ", err) }
      rows[[j]] <- row
    }
    # Agreement of every draw's score with the full-set score, across the cells of this cell type
    for (j in seq_along(cols)) {
      ok <- !is.na(sc[, j]) & !is.na(sc[, "full"])
      rows[[j]]$cor_full <- if (sum(ok) > 2) suppressWarnings(cor(sc[ok, j], sc[ok, "full"])) else NA_real_
    }
    list(ids = data.frame(cell = colnames(x), cell_type = ct, condition = cond, row.names = NULL),
         sc = sc, info = dplyr::bind_rows(lapply(rows, as.data.frame)))
  }, error = function(e) {
    message("  failed: ", conditionMessage(e))
    list(info = data.frame(cell_type = ct, draw = NA, error = conditionMessage(e)))
  })
  info[[ct]] <- res_ct$info
  if (!is.null(res_ct$sc)) scores[[ct]] <- cbind(res_ct$ids, as.data.frame(res_ct$sc, row.names = NULL))
}

################################################################################################################
# Outputs
if (length(scores) == 0) stop("Every cell type failed (first error: ", info[[1]]$error[1], ")")
wide <- dplyr::bind_rows(scores)
info <- dplyr::bind_rows(info)
f_wide <- file.path(res_dir, "activity_scores_wide.csv")
if (requireNamespace("data.table", quietly = TRUE)) data.table::fwrite(wide, f_wide, na = "") else write.csv(wide, f_wide, row.names = FALSE, na = "")
write.csv(info, file.path(res_dir, "subsample_info.csv"), row.names = FALSE)
write.csv(data.frame(setting = c("gene_set", "score", "fractions", "n_draws", "seed", "ref_genes", "keep_major",
                                 "n_genes_set", "n_major", "type_tag", "type_col", "regress_vars", "npcs", "pca_approx",
                                 "min_cells_type", "min_cells_gene", "date"),
                     value = c(gs_sub, "AS_PCA_all", paste(fractions, collapse = ";"), n_draws, seed_sub, ref_genes,
                               keep_major, length(genes_set), length(major_set), type_tag, type_col,
                               paste(regress_vars, collapse = ";"), npcs, pca_approx, min_cells_type, min_cells_gene,
                               format(Sys.time(), "%Y-%m-%d %H:%M"))),
          file.path(res_dir, "subsample_settings.csv"), row.names = FALSE)

# The full set must reproduce AS_PCA_all of the benchmark run
f_bench <- file.path(out_dir, type_tag, paste0("activity_scores_", gs_sub, ".csv"))
if (file.exists(f_bench)) {
  b  <- read.csv(f_bench, stringsAsFactors = FALSE)
  m  <- match(wide$cell, b$cell)
  v  <- b$AS_PCA_all[m]
  ok <- !is.na(v) & !is.na(wide$full)
  cmp <- data.frame(file = f_bench, n_cells = nrow(wide), n_in_file = sum(!is.na(m)), n_both_scored = sum(ok),
                    n_scored_here_only = sum(!is.na(wide$full) & is.na(v)), n_scored_there_only = sum(is.na(wide$full) & !is.na(v)),
                    n_there_not_here = sum(!is.na(b$AS_PCA_all) & !(b$cell %in% wide$cell) & b$cell_type %in% cell_types),
                    max_abs_diff = if (any(ok)) max(abs(wide$full[ok] - v[ok])) else NA_real_)
  write.csv(cmp, file.path(res_dir, "full_vs_benchmark.csv"), row.names = FALSE)
  message("Full set vs ", basename(f_bench), ": ", cmp$n_both_scored, " cells scored in both, max |difference| ",
          signif(cmp$max_abs_diff, 3), ", ", cmp$n_scored_here_only + cmp$n_scored_there_only + cmp$n_there_not_here,
          " scored in one only (incl. ", cmp$n_there_not_here, " benchmark cells of cell types that failed here)")
} else {
  message("No benchmark score file ", f_bench, " to compare the full set with")
}
if ("error" %in% names(info) && any(!is.na(info$error))) {
  message(sum(!is.na(info$error)), " cell type / draw combinations failed; see the error column of subsample_info.csv")
}
message("Done: ", length(scores), " cell types x ", length(cols), " scores; results in ", res_dir)
