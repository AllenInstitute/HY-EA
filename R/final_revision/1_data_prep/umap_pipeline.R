# umap_pipeline.R - R port of the UMAP logic in
#   Cluster_and_UMAP_without_integration_HYEA.ipynb  -> mode = "pre_scvi"
#   Cluster_and_UMAP_with_integration_HYEA.ipynb     -> mode = "post_scvi"
#
#   pre_scvi : scale genes (z-score, clip at 10) -> PCA (50) -> UMAP on PC 1-10
#   post_scvi: UMAP on the provided scVI latent, dims 1-32 (no PCA, no model needed)
#   both     : 23 neighbours; UMAP settings = scanpy defaults
#              (euclidean, min_dist 0.5, spread 1, spectral init)
#
# Input : .h5ad path, .rds path, or a Seurat object.
# Needs : Seurat >= 5 (brings uwot, irlba, RANN, matrixStats, ggplot2); hdf5r for .h5ad.
#
#   source("umap_pipeline.R")
#   obj <- hyea_umaps("adata.h5ad", "pre_scvi",  out_dir = "HYEA_UMAPs_v4")
#   obj <- hyea_umaps(seurat_obj,   "post_scvi", out_dir = "HYEA_UMAPs_v4", scvi = "scVI")
#   plot_umap(obj, "dataset", reduction = "pre_scvi")   # UMAPs are kept as umap_pre_scvi / umap_post_scvi
# or
#   Rscript umap_pipeline.R <input> <pre_scvi|post_scvi> [out_dir] [scvi reduction | X_scVI.csv]

suppressPackageStartupMessages({ library(Seurat); library(ggplot2) })

# ---- input -------------------------------------------------------------------

# Minimal h5ad reader (anndata >= 0.7): X, obs, var names and dense obsm entries.
# X goes into the "data" layer untouched (the notebooks scale adata.X as-is);
# obsm entries become reductions ("X_scVI" -> "scVI"). read_X = FALSE skips X,
# which post-scVI does not need.
read_h5ad <- function(path, read_X = TRUE) {
  h5 <- hdf5r::H5File$new(path, mode = "r"); on.exit(h5$close_all())
  obs <- h5_df(h5[["obs"]]); genes <- h5_index(h5[["var"]])
  X <- if (read_X) h5_matrix(h5[["X"]]) else
    Matrix::sparseMatrix(integer(0), integer(0), x = numeric(0), dims = c(length(genes), nrow(obs)))
  dimnames(X) <- list(genes, rownames(obs))                   # genes x cells
  obj <- suppressWarnings(CreateSeuratObject(CreateAssay5Object(data = X), meta.data = obs))
  if (h5$exists("obsm")) for (nm in names(h5[["obsm"]])) {
    d <- h5[["obsm"]][[nm]]
    if (!inherits(d, "H5Group") && length(d$dims) == 2) obj <- add_embedding(obj, t(d$read()), sub("^X_", "", nm))
  }
  obj
}

h5_attr <- function(x, a, default = NULL) if (x$attr_exists(a)) hdf5r::h5attr(x, a) else default
h5_factor <- function(codes, cats) { codes[codes < 0] <- NA; factor(cats[codes + 1L], levels = cats) }

h5_index <- function(g) make.unique(as.character(g[[h5_attr(g, "_index")]]$read()))  # dup names -> unique

h5_df <- function(g) {
  df <- data.frame(row.names = h5_index(g))
  for (col in setdiff(h5_attr(g, "column-order"), "")) {
    x <- g[[col]]; enc <- h5_attr(x, "encoding-type", "")
    df[[col]] <- if (enc == "categorical") h5_factor(x[["codes"]]$read(), x[["categories"]]$read())
      else if (grepl("^nullable", enc)) replace(x[["values"]]$read(), as.logical(x[["mask"]]$read()), NA)
      else if (g$exists("__categories") && g[["__categories"]]$exists(col))   # anndata < 0.8
        h5_factor(x$read(), g[["__categories"]][[col]]$read())
      else x$read()
  }
  df
}

h5_matrix <- function(x) {  # returns genes x cells
  if (!inherits(x, "H5Group")) return(x$read())               # dense: hdf5r already transposes
  fmt <- h5_attr(x, "encoding-type", paste0(h5_attr(x, "h5sparse_format"), "_matrix"))
  p <- x[["indptr"]]$read(); shape <- h5_attr(x, "shape")
  if (max(p) > .Machine$integer.max)
    stop("X has > 2^31 non-zeros (R's sparse-matrix limit). Write the h5ad with only the genes ",
         "you need (e.g. the scVI genes), or pass the Seurat object instead", call. = FALSE)
  m <- new("dgCMatrix", i = as.integer(x[["indices"]]$read()), p = as.integer(p),
           x = as.numeric(x[["data"]]$read()), Dim = as.integer(if (fmt == "csr_matrix") rev(shape) else shape))
  if (fmt == "csr_matrix") m else Matrix::t(m)                 # CSR(cells x genes) == CSC(genes x cells)
}

load_input <- function(x, read_X = TRUE) {
  if (inherits(x, "Seurat")) return(x)
  if (grepl("\\.h5ad$", x, ignore.case = TRUE)) return(read_h5ad(x, read_X))
  if (grepl("\\.rds$", x, ignore.case = TRUE)) return(readRDS(x))
  stop("input must be a Seurat object or a .h5ad / .rds path")
}

# Attach a cells x dims matrix as a reduction. `emb` may also be a CSV such as the
# notebook's X_scVI.csv (cell names in column 1, possibly duplicated).
add_embedding <- function(obj, emb, name = "scVI") {
  if (is.character(emb)) {
    df <- read.csv(emb, check.names = FALSE)
    emb <- as.matrix(df[-1]); rownames(emb) <- make.unique(as.character(df[[1]]))
  }
  emb <- as.matrix(emb)
  if (!is.null(rownames(emb)) && all(Cells(obj) %in% rownames(emb))) emb <- emb[Cells(obj), , drop = FALSE]
  else if (nrow(emb) == ncol(obj)) rownames(emb) <- Cells(obj)  # assume same cell order
  else stop("embedding rows do not match the cells of the object")
  key <- paste0(gsub("[^A-Za-z0-9]", "", name), "_")
  colnames(emb) <- paste0(key, seq_len(ncol(emb)))
  obj[[name]] <- CreateDimReducObject(embeddings = emb, key = key, assay = DefaultAssay(obj))
  obj
}

find_reduction <- function(obj, name) {  # "X_scVI" / "scVI" / "integrated.scvi" all resolve
  r <- Reductions(obj); key <- tolower(sub("^X_", "", name))
  hit <- r[tolower(r) == key]
  if (!length(hit)) hit <- r[grepl(key, tolower(r), fixed = TRUE)]
  if (length(hit) != 1) stop("reduction '", name, "' not found (or ambiguous); available: ",
                             paste(r, collapse = ", "))
  hit
}

# ---- core --------------------------------------------------------------------

# sc.pp.scale(max_value = 10) + sklearn PCA(n_components = 50) on `features`.
# The dense scaled matrix is filled straight from each (possibly split) layer: sparse layers
# are never joined, so > 2^31 non-zeros across all layers is fine. Scaling is over all cells.
# features = NULL: VariableFeatures() if set, else all genes (the notebook used all 6000).
run_pca <- function(obj, layer = "data", features = NULL, n_pcs = 50, seed = 0) {
  assay <- DefaultAssay(obj); lays <- Layers(obj)
  use <- grep(paste0("^", layer, "($|\\.)"), lays, value = TRUE)     # "data" or split "data.<x>"
  if (!length(use)) { message("layer '", layer, "' not found, using 'counts'")
                      use <- grep("^counts($|\\.)", lays, value = TRUE) }
  if (is.null(features)) features <- VariableFeatures(obj)
  if (!length(features)) features <- rownames(obj)
  features <- intersect(features, rownames(obj))
  message(sprintf("scaling %d genes x %d cells from layer(s) %s (dense, ~%.0f GB)", length(features),
                  ncol(obj), paste(use, collapse = ", "), 8e-9 * length(features) * ncol(obj)))
  Z <- matrix(0, length(features), ncol(obj), dimnames = list(features, Cells(obj)))
  for (l in use) {
    m <- LayerData(obj, layer = l)
    fi <- match(features, rownames(m)); ok <- which(!is.na(fi))      # genes absent from a layer stay 0
    cj <- match(colnames(m), Cells(obj))
    for (j in split(seq_len(ncol(m)), ceiling(seq_len(ncol(m)) / 2e4)))
      Z[ok, cj[j]] <- as.matrix(m[fi[ok], j, drop = FALSE])
  }
  for (b in split(seq_len(nrow(Z)), ceiling(seq_len(nrow(Z)) / 100))) {  # z-score (ddof 1), clip at 10
    B <- Z[b, , drop = FALSE]; s <- sqrt(matrixStats::rowVars(B)); s[s == 0] <- 1
    Z[b, ] <- pmin((B - rowMeans(B)) / s, 10)
  }
  set.seed(seed)
  sv <- irlba::irlba(Z, nv = n_pcs)                            # Z = U D V'; no t(Z) copy
  pcs <- sv$v %*% diag(sv$d)                                   # = sklearn fit_transform (up to sign)
  dimnames(pcs) <- list(colnames(Z), paste0("PC_", seq_len(n_pcs)))
  load <- sv$u; dimnames(load) <- list(rownames(Z), colnames(pcs))
  ratio <- sv$d^2 / (ncol(Z) - 1) / sum(matrixStats::rowVars(Z))  # = explained_variance_ratio_
  obj[["pca"]] <- CreateDimReducObject(embeddings = pcs, loadings = load, stdev = sv$d / sqrt(ncol(Z) - 1),
                                       key = "PC_", assay = assay, misc = list(variance_ratio = ratio))
  obj
}

# sc.pp.neighbors(n_neighbors = 23, n_pcs = 10 | 32 [, use_rep = "X_scVI"]) + sc.tl.umap().
# `...` goes to uwot::umap (e.g. n_threads, n_sgd_threads, n_epochs).
run_umap <- function(obj, mode = c("pre_scvi", "post_scvi"), reduction = "scVI",
                     dims = if (mode == "pre_scvi") 1:10 else 1:32, n_neighbors = 23,
                     min_dist = 0.5, spread = 1, metric = "euclidean", init = "spectral", seed = 0,
                     layer = "data", features = NULL, n_pcs = 50, ...) {
  mode <- match.arg(mode)
  check_args(names(list(...)), setdiff(names(formals(uwot::umap)), "X"))
  if (mode == "pre_scvi") { obj <- run_pca(obj, layer, features, n_pcs, seed); reduction <- "pca" }
  else reduction <- find_reduction(obj, reduction)
  E <- Embeddings(obj, reduction)
  if (max(dims) > ncol(E)) { warning(reduction, " has only ", ncol(E), " dims"); dims <- dims[dims <= ncol(E)] }
  set.seed(seed)
  um <- uwot::umap(E[, dims, drop = FALSE], n_neighbors = n_neighbors, min_dist = min_dist,
                   spread = spread, metric = metric, init = init, ...)
  key <- paste0("UMAP", sub("_scvi$", "", mode), "_")           # unique key per UMAP: UMAPpre_ / UMAPpost_
  dimnames(um) <- list(Cells(obj), paste0(key, 1:2))
  obj[[paste0("umap_", mode)]] <- CreateDimReducObject(embeddings = um, key = key, assay = DefaultAssay(obj),
    misc = list(reduction = reduction, dims = dims, n_neighbors = n_neighbors, min_dist = min_dist))
  obj
}

# KNeighborsClassifier(n_neighbors = k) trained on `ref` cells in scVI space, predicting
# every cell (uniform weights, exact neighbours, ties -> first label in sorted order).
transfer_labels_knn <- function(obj, ref, label_col = "Author_CellType", k = 19, reduction = "scVI") {
  E <- Embeddings(obj, find_reduction(obj, reduction))
  lab <- as.character(obj[[label_col, drop = TRUE]]); ref <- ref & !is.na(lab)
  if (sum(ref) < k) stop("only ", sum(ref), " labelled reference cells; need at least k = ", k, call. = FALSE)
  lev <- sort(unique(lab[ref]), method = "radix"); L <- length(lev)
  nn <- RANN::nn2(E[ref, , drop = FALSE], E, k = k)$nn.idx
  key <- (rep(seq_len(nrow(E)), k) - 1) * L + match(lab[ref], lev)[as.vector(nn)]  # (cell, label)
  u <- unique(key); cnt <- tabulate(match(key, u))
  cell <- (u - 1) %/% L + 1; code <- (u - 1) %% L + 1
  o <- order(cell, -cnt, code); top <- o[!duplicated(cell[o])]           # majority vote per cell
  data.frame(label = lev[code[top]], prob = cnt[top] / k, row.names = rownames(E))
}

# WB_best.cl / predicted AIT21 'cl' -> <prefix>_{cluster,subclass,class}_pred via AIT21_cl_df.tsv
add_ait21_labels <- function(obj, cl, cl_df, prefix = "AIT21") {
  key <- as.character(as.integer(as.numeric(as.character(cl))))       # python: str(int(float(x)))
  m <- match(key, as.character(cl_df$cl))
  AddMetaData(obj, setNames(data.frame(key, cl_df$subclass_id_label[m], cl_df$class_id_label[m],
                                       row.names = Cells(obj)),
                            paste0(prefix, c("_cluster_pred", "_subclass_pred", "_class_pred"))))
}

# ---- plots -------------------------------------------------------------------

SCANPY_20 <- c("#1f77b4", "#ff7f0e", "#279e68", "#d62728", "#aa40fc", "#8c564b", "#e377c2",
               "#b5bd61", "#17becf", "#aec7e8", "#ffbb78", "#98df8a", "#ff9896", "#c5b0d5",
               "#c49c94", "#f7b6d2", "#dbdb8d", "#9edae5", "#ad494a", "#8c6d31")

# A csv/tsv path or an already-loaded data.frame; checks that the needed columns exist
as_table <- function(x, need) {
  if (is.character(x) && length(x) == 1)
    x <- if (grepl("\\.tsv$", x, ignore.case = TRUE)) read.delim(x, check.names = FALSE) else read.csv(x, check.names = FALSE)
  x <- as.data.frame(x)
  miss <- setdiff(need, names(x))
  if (length(miss)) stop("table lacks column(s) ", paste(miss, collapse = ", "),
                         "; it has: ", paste(head(names(x), 12), collapse = ", "), call. = FALSE)
  x
}

# Palette: a path or data.frame with label + colour columns, or a named colour vector
read_palette <- function(x, label_col, color_col) {
  if (is.character(x) && !is.null(names(x))) return(x)
  p <- as_table(x, c(label_col, color_col)); setNames(as.character(p[[color_col]]), p[[label_col]])
}

# Misspelled arguments would otherwise fall silently into `...`
check_args <- function(given, allowed) {
  bad <- setdiff(given, c(allowed, ""))
  if (!length(bad)) return(invisible())
  hint <- vapply(bad, function(b) paste(allowed[adist(b, allowed) <= 2], collapse = " / "), "")
  stop("unsupported argument(s): ", paste0(bad, ifelse(nzchar(hint), paste0(" (did you mean ", hint, "?)"), ""),
                                       collapse = ", "), call. = FALSE)
}

save_plot <- function(p, stem, width = 6, height = 5, formats = c("png", "svg", "pdf")) {
  for (f in formats) ggsave(paste0(stem, ".", f), p, width = width, height = height, dpi = 300,
    device = if (f == "svg" && !requireNamespace("svglite", quietly = TRUE)) grDevices::svg else f)
}

# Categorical palette -> colours named by label. Accepts a named vector (used as is), a
# data.frame (colour column = name ending in "color"/"colour", else the 2nd column; label
# column = the one matching most labels), or an unnamed vector of exactly one colour per label.
as_palette <- function(x, grp, what = "") {
  if (is.null(x) || !is.null(names(x)) && !is.data.frame(x)) return(x)
  if (is.data.frame(x)) {
    cc <- c(grep("colou?r$", names(x), ignore.case = TRUE, value = TRUE), names(x)[2])[1]
    lc <- names(x)[which.max(vapply(x, function(col) sum(grp %in% as.character(col)), 0))]
    return(setNames(as.character(x[[cc]]), as.character(x[[lc]])))
  }
  if (length(x) != length(grp))
    stop("unnamed palette for '", what, "' has ", length(x), " colours for ", length(grp),
         " labels; name it, e.g. setNames(df$color, df$label)", call. = FALSE)
  message("'", what, "': unnamed palette assigned to labels in sorted order")
  setNames(x, grp)
}

# Which UMAP to plot: "pre_scvi" / "post_scvi" (made by run_umap / hyea_umaps) or any
# reduction name. NULL = the only UMAP present (falls back to a plain "umap" reduction).
pick_umap <- function(obj, reduction = NULL) {
  r <- if (is.null(reduction)) intersect(c("umap_pre_scvi", "umap_post_scvi"), Reductions(obj))
       else if (reduction %in% c("pre_scvi", "post_scvi")) paste0("umap_", reduction) else reduction
  if (is.null(reduction) && !length(r)) r <- intersect("umap", Reductions(obj))
  if (length(r) > 1) stop("the object has both UMAPs; choose one with reduction = \"pre_scvi\" or \"post_scvi\"", call. = FALSE)
  if (!length(r) || !r %in% Reductions(obj))
    stop("UMAP not found: ", if (is.null(reduction)) "none in the object" else r,
         "; reductions present: ", paste(Reductions(obj), collapse = ", "), call. = FALSE)
  r
}

# sc.pl.umap(color = group_by, palette = colors); >100k cells are rasterised automatically.
# `reduction`: which UMAP, see pick_umap(). Numeric columns with > 30 distinct values get a
# gradient; `colors` then gives its stops,
# e.g. c("lightgrey", "red"). Categorical columns: see as_palette().
plot_umap <- function(obj, group_by, colors = NULL, file = NULL, reduction = NULL, ...) {
  reduction <- pick_umap(obj, reduction)
  v <- obj[[group_by, drop = TRUE]]
  if (is.numeric(v) && length(unique(v)) > 30) {
    p <- if (is.null(colors)) FeaturePlot(obj, features = group_by, reduction = reduction, ...)
         else FeaturePlot(obj, features = group_by, reduction = reduction, cols = unname(colors), ...)
    p <- p + labs(x = "UMAP_1", y = "UMAP_2")
    if (!is.null(file)) save_plot(p, file)
    return(invisible(p))
  }
  grp <- sort(unique(na.omit(as.character(v))))
  colors <- as_palette(colors, grp, group_by)
  cols <- if (!is.null(colors)) unname(colors[grp])
          else if (length(grp) <= 20) SCANPY_20[seq_along(grp)] else scales::hue_pal()(length(grp))
  if (anyNA(cols)) { warning(sum(is.na(cols)), " ", group_by, " levels have no colour; grey used"); cols[is.na(cols)] <- "grey70" }
  ncol <- if (length(grp) <= 14) 1 else if (length(grp) <= 30) 2 else 3  # scanpy legend layout
  p <- DimPlot(obj, reduction = reduction, group.by = group_by, cols = setNames(cols, grp), ...) +
    labs(x = "UMAP_1", y = "UMAP_2") +
    guides(color = guide_legend(ncol = ncol, override.aes = list(size = 3))) +
    theme(legend.text = element_text(size = if (length(grp) > 14) 6 else 9))
  if (!is.null(file)) save_plot(p, file, width = 5 + 2 * ncol, height = max(5, 1 + 0.15 * ceiling(length(grp) / ncol)))
  invisible(p)
}

plot_pca_variance <- function(obj, file = NULL) {
  r <- obj[["pca"]]@misc$variance_ratio
  p <- ggplot(data.frame(PC = seq_along(r), ratio = r), aes(PC, ratio)) + geom_point() + theme_classic() +
    labs(x = "PC", y = "Variance Explained Ratio", title = "PC vs Variance Explained")
  if (!is.null(file)) save_plot(p, file)
  invisible(p)
}

# ---- driver ------------------------------------------------------------------

# Full notebook equivalent: annotate, embed, (post-scVI) KNN-transfer AIT21 labels, write
# UMAP_<tag>_df.csv and UMAP_<tag>_<column>.{png,svg,pdf}; returns the Seurat object.
# `scvi`: reduction name, or a matrix / CSV of scVI coordinates (post_scvi only).
# `cl_df`, `class_colors`, `subclass_colors`: file paths or already-loaded data.frames.
# `cl_col` / `batch_col` / `label_col`: metadata columns holding WB_best.cl, the dataset,
# and the KNN training labels (reference = cells whose batch matches `knn_ref`).
# `color_by`: extra metadata columns to plot, besides dataset / AIT21 labels.
# `colors`: palettes per column (each such column is plotted too), e.g.
#   list(flag = c("> thr" = "red", "<= thr" = "grey70"),      # categorical: named vector
#        score = c("lightgrey", "red"),                       # continuous: gradient stops
#        rf_class = class.df)                                 # table with label + colour columns
hyea_umaps <- function(input, mode = c("pre_scvi", "post_scvi"), out_dir = "HYEA_UMAPs",
                       scvi = "scVI", knn_k = 19,
                       cl_df = "/root/capsule/BICCN/CSVs/AIT21_cl_df.tsv",
                       class_colors = "/root/capsule/BICCN/CSVs/WB_colorpal - classes.csv",
                       subclass_colors = "/root/capsule/BICCN/CSVs/WB_colorpal - subclasses.csv",
                       cl_col = "WB_best.cl", batch_col = "batch", label_col = "Author_CellType",
                       knn_ref = "^AIT21", color_by = NULL, colors = list(), ...) {
  mode <- match.arg(mode); post <- mode == "post_scvi"
  if (!is.list(colors) || is.data.frame(colors))
    stop("`colors` must be a named list, e.g. list(my_column = c(labelA = \"#FF0000\"))", call. = FALSE)
  color_by <- unique(c(color_by, names(colors)))
  check_args(names(list(...)), setdiff(c(names(formals(hyea_umaps)), names(formals(run_umap)),
                                         names(formals(uwot::umap))), c("obj", "reduction", "X", "...")))
  # tables first, so a bad path or column fails before the (slow) data load
  cl_df <- as_table(cl_df, c("cl", "subclass_id_label", "class_id_label"))
  pal <- list(subclass = read_palette(subclass_colors, "subclass_id_label", "subclass_color"),
              class = read_palette(class_colors, "class_id_label", "class_color"))
  tag <- if (post) "integrated" else "not_integrated"
  out <- function(x) file.path(out_dir, x)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  obj <- load_input(input, read_X = !post)
  if (post && !(is.character(scvi) && length(scvi) == 1 && !file.exists(scvi))) {
    obj <- add_embedding(obj, scvi, "scVI"); scvi <- "scVI"
  }
  md <- obj[[]]
  miss <- setdiff(c(batch_col, cl_col, if (post && knn_k > 0) label_col), names(md))
  if (length(miss)) message("metadata column(s) not found, their labels/plots are skipped: ",
                            paste(miss, collapse = ", "))
  made <- c("dataset", "AIT21_knn_prob", outer(c("AIT21", "AIT21_knn"), c("_cluster_pred", "_subclass_pred", "_class_pred"), paste0))
  bad <- setdiff(color_by, c(names(md), made))   # fail before the slow KNN / PCA / UMAP
  if (length(bad)) stop("color_by column(s) not in metadata: ", paste(bad, collapse = ", "), call. = FALSE)
  if (batch_col %in% names(md)) {
    b <- as.character(md[[batch_col]])
    obj$dataset <- ifelse(grepl("hypoMap", b), "HypoMap", b)
  }
  if (cl_col %in% names(md)) obj <- add_ait21_labels(obj, md[[cl_col]], cl_df, "AIT21")
  if (post && knn_k > 0 && all(c(batch_col, label_col) %in% names(md))) {
    ref <- grepl(knn_ref, md[[batch_col]]) & !is.na(md[[label_col]])
    if (sum(ref) < knn_k) {
      tb <- sort(table(md[[batch_col]], useNA = "ifany"), decreasing = TRUE)
      stop("KNN reference has ", sum(ref), " cells (needs >= knn_k = ", knn_k, "): cells whose '", batch_col,
           "' matches knn_ref = \"", knn_ref, "\" and whose '", label_col, "' is not NA.\n  '", batch_col,
           "' values: ", paste0(head(names(tb), 15), " (", head(tb, 15), ")", collapse = ", "),
           "\n  Set knn_ref (regex for the reference datasets) / label_col, or knn_k = 0 to skip KNN.", call. = FALSE)
    }
    message("KNN label transfer: ", sum(ref), " reference cells, k = ", knn_k)
    knn <- transfer_labels_knn(obj, ref, label_col, knn_k, scvi)
    obj <- add_ait21_labels(obj, knn$label, cl_df, "AIT21_knn")
    obj$AIT21_knn_prob <- knn$prob
    if (all(is.na(obj$AIT21_knn_subclass_pred)))
      message("KNN labels from '", label_col, "' do not match cl_df$cl, so AIT21_knn_subclass/class_pred are NA; ",
              "label_col should hold AIT21 cluster ids ('cl', e.g. \"128\")")
  }
  if (length(skip <- setdiff(color_by, names(obj[[]]))))
    message("color_by column(s) not created (inputs missing), skipped: ", paste(skip, collapse = ", "))

  obj <- run_umap(obj, mode, reduction = scvi, ...)
  if (!post) plot_pca_variance(obj, out("PCA_not_integrated"))
  write.csv(Embeddings(obj, paste0("umap_", mode)), out(paste0("UMAP_", tag, "_df.csv")))
  defaults <- intersect(c("dataset", "AIT21_subclass_pred", "AIT21_class_pred",
                          "AIT21_knn_subclass_pred", "AIT21_knn_class_pred"), names(obj[[]]))
  for (g in intersect(unique(c(defaults, color_by)), names(obj[[]]))) {
    p <- colors[[g]]
    if (is.null(p) && grepl("^AIT21.*_(sub)?class_pred$", g)) p <- pal[[if (grepl("subclass", g)) "subclass" else "class"]]
    tryCatch(plot_umap(obj, g, p, out(paste0("UMAP_", tag, "_", gsub("[^A-Za-z0-9._-]+", "_", g))), reduction = mode),
             error = function(e) warning("plot '", g, "' failed (result kept; redo with plot_umap()): ",
                                         conditionMessage(e), call. = FALSE))
  }
  obj
}

if (sys.nframe() == 0L && !interactive()) {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) < 2) stop("usage: Rscript umap_pipeline.R <input> <pre_scvi|post_scvi> [out_dir] [scvi]")
  invisible(hyea_umaps(a[1], a[2], out_dir = if (length(a) > 2) a[3] else "HYEA_UMAPs",
                       scvi = if (length(a) > 3) a[4] else "scVI"))
}
