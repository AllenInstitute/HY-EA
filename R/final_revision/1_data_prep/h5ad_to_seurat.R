# Convert an .h5ad (AnnData) file to a Seurat object, using hdf5r only
# (no Python / reticulate needed).
#
# Usage:
#   source("h5ad_to_seurat.R")
#   seu <- h5ad_to_seurat("data.h5ad")
#   seu <- h5ad_to_seurat("data.h5ad", counts_layer = "counts", data_layer = "X")
#   saveRDS(seu, "data.rds")
#
# What is transferred:
#   X / layers / raw/X -> "counts" and (optionally) "data" layers of the RNA assay
#   obs                -> seu@meta.data (categoricals become factors)
#   var                -> seu[["RNA"]] feature metadata
#   obsm (X_pca, X_umap, ...) -> dimensional reductions ("pca", "umap", ...)
#
# Required packages: hdf5r, Matrix, Seurat (>= 5)

suppressPackageStartupMessages({
  library(hdf5r)
  library(Matrix)
  library(Seurat)
})

# Attribute value, or `default` when it is missing or empty. Reading an empty
# (zero-length or null-dataspace) attribute fails on some hdf5r/HDF5 builds
# with "H5Aread(): null attribute buffer", so the size is checked first.
.attr <- function(obj, name, default = NULL) {
  if (!obj$attr_exists(name)) return(default)
  a <- obj$attr_open(name)
  on.exit(a$close())
  if (a$get_space()$get_simple_extent_npoints() == 0) return(default)
  a$read()
}

# Row/column names of obs (cells) or var (genes).
.read_index <- function(h5, group) {
  grp <- h5[[group]]
  idx <- .attr(grp, "_index", default = "_index")
  if (!grp$exists(idx)) {
    idx <- intersect(c("_index", "index", "obs_names", "var_names"), names(grp))[1]
  }
  as.character(grp[[idx]][])
}

# h5py booleans can come back from hdf5r as logical, a FALSE/TRUE factor, or 0/1.
.as_logical <- function(x) {
  if (is.logical(x)) return(x)
  if (is.factor(x) || is.character(x)) return(as.character(x) == "TRUE")
  as.logical(as.integer(x))
}

# One obs/var column. Handles plain arrays, categoricals (codes + categories), and
# anndata >= 0.10 nullable integer / boolean / string columns (values + mask).
.read_column <- function(h5, group, col) {
  node <- h5[[group]][[col]]
  enc  <- .attr(node, "encoding-type", default = "")
  if (inherits(node, "H5Group")) {
    if (enc == "categorical" || node$exists("codes")) {  # anndata >= 0.8 categorical
      codes <- node[["codes"]][]
      cats  <- as.character(node[["categories"]][])
      return(factor(ifelse(codes < 0, NA, cats[codes + 1]), levels = cats))
    }
    if (node$exists("values") && node$exists("mask")) {  # nullable-* columns
      vals <- node[["values"]][]
      if (enc == "nullable-boolean") vals <- .as_logical(vals)
      if (is.factor(vals)) vals <- as.character(vals)
      vals[.as_logical(node[["mask"]][])] <- NA          # mask TRUE = missing
      return(vals)
    }
    stop("unsupported encoding '", enc, "'")
  }
  vals <- node[]
  grp  <- h5[[group]]                                   # anndata < 0.8 categorical
  if (grp$exists("__categories") && grp[["__categories"]]$exists(col)) {
    cats <- as.character(grp[["__categories"]][[col]][])
    vals <- factor(ifelse(vals < 0, NA, cats[vals + 1]), levels = cats)
  } else if (is.factor(vals) && identical(levels(vals), c("FALSE", "TRUE"))) {
    vals <- .as_logical(vals)                            # h5py bool enum
  }
  vals
}

# All columns of obs or var as a data.frame with the given row names, in the
# original column order. Columns that cannot be read are skipped with a warning.
.read_df <- function(h5, group, row_names) {
  grp  <- h5[[group]]
  cols <- setdiff(names(grp), c("_index", "__categories"))
  ord  <- .attr(grp, "column-order")
  if (length(ord) > 0) {
    ord  <- as.character(ord)
    cols <- c(intersect(ord, cols), setdiff(cols, ord))
  }
  df <- data.frame(row.names = row_names)
  skipped <- character(0)
  for (col in cols) {
    v <- tryCatch(.read_column(h5, group, col),
                  error = function(e) { skipped[col] <<- conditionMessage(e); NULL })
    if (is.null(v)) next
    if (!is.null(dim(v)) || length(v) != length(row_names)) {
      skipped[col] <- "not a 1-D column of the right length"
      next
    }
    df[[col]] <- v
  }
  if (length(skipped) > 0) {
    warning(sprintf("Skipped %s columns: %s", group,
                    paste0(names(skipped), " (", skipped, ")", collapse = "; ")))
  }
  df
}

# Elements from..to (1-based, inclusive) of a 1-D dataset, read as one hyperslab
# so that offsets beyond the 32-bit integer range work.
.read_range <- function(ds, from, to) {
  n <- to - from + 1
  if (n <= 0) return(ds[integer(0)])
  space <- ds$get_space()
  space$select_hyperslab(start = from, count = n)
  ds$read_low_level(file_space = space, mem_space = H5S$new(dims = n, maxdims = n))
}

# Split cells 1..n into consecutive chunks holding at most max_nnz nonzeros each.
# p is the (0-based) CSR indptr, length n + 1. Returns a list of c(first, last).
.cell_chunks <- function(p, max_nnz) {
  n <- length(p) - 1
  chunks <- list()
  first <- 1
  while (first <= n) {
    last <- findInterval(p[first] + max_nnz, p) - 1   # largest cell that still fits
    if (last < first) stop("A single cell has more than max_nnz nonzeros")
    last <- min(last, n)
    chunks[[length(chunks) + 1]] <- c(first, last)
    first <- last + 1
  }
  chunks
}

# Returns a list of genes x cells dgCMatrix pieces from X, raw/X, or layers/<name>.
# AnnData stores cells x genes, so we transpose as needed. R sparse matrices hold
# at most 2^31 - 1 nonzeros, so bigger CSR matrices are split into cell chunks
# (either computed from max_nnz, or given as `chunks` to match another layer).
.read_matrix <- function(h5, layer = "X", max_nnz = .Machine$integer.max, chunks = NULL) {
  path <- switch(layer, X = "X", raw = "raw/X", file.path("layers", layer))
  if (!h5$exists(path)) stop("Matrix '", path, "' not found in h5ad file")
  node <- h5[[path]]

  if (inherits(node, "H5D")) {
    # Dense: hdf5r reverses HDF5 dims, so (cells, genes) comes back as genes x cells.
    m <- node[, ]
    if (is.null(chunks)) chunks <- list(c(1, ncol(m)))
    return(lapply(chunks, function(ch) as(m[, ch[1]:ch[2], drop = FALSE], "CsparseMatrix")))
  }

  enc     <- .attr(node, "encoding-type", default = paste0(.attr(node, "h5sparse_format"), "_matrix"))
  shape   <- .attr(node, "shape", default = .attr(node, "h5sparse_shape"))
  n_cells <- shape[1]
  n_genes <- shape[2]
  p       <- as.numeric(node[["indptr"]][])   # double: may exceed the int range
  nnz     <- p[length(p)]

  if (enc == "csc_matrix") {
    if (nnz > .Machine$integer.max) {
      stop("CSC matrix with ", format(nnz, big.mark = ","), " nonzeros is too large to ",
           "read in chunks; re-save it as CSR in Python (adata.X = adata.X.tocsr())")
    }
    x <- as.numeric(node[["data"]][])
    i <- node[["indices"]][]
    return(list(t(sparseMatrix(i = i + 1, p = p, x = x, dims = c(n_cells, n_genes)))))
  }
  if (enc != "csr_matrix") stop("Unsupported matrix encoding: ", enc)

  # CSR of (cells x genes) == CSC of (genes x cells): no transpose needed.
  if (is.null(chunks)) chunks <- .cell_chunks(p, max_nnz)
  if (length(chunks) > 1) {
    message(sprintf("'%s' has %s nonzeros; reading it as %d chunks of cells",
                    path, format(nnz, big.mark = ","), length(chunks)))
  }
  lapply(chunks, function(ch) {
    from <- p[ch[1]] + 1
    to   <- p[ch[2] + 1]
    if (to - from + 1 > .Machine$integer.max) {
      stop("Chunk of '", path, "' exceeds 2^31 - 1 nonzeros")
    }
    sparseMatrix(i    = .read_range(node[["indices"]], from, to) + 1,
                 p    = as.integer(p[ch[1]:(ch[2] + 1)] - p[ch[1]]),
                 x    = as.numeric(.read_range(node[["data"]], from, to)),
                 dims = c(n_genes, ch[2] - ch[1] + 1))
  })
}

# max_nnz: nonzeros per counts layer. Matrices above it (by default, above R's
# 2^31 - 1 limit) are split by cells into layers counts.1, counts.2, ... (and
# data.1, data.2, ...), which Seurat v5 functions handle per layer.
h5ad_to_seurat <- function(file, counts_layer = "X", data_layer = NULL,
                           assay = "RNA", project = "h5ad",
                           max_nnz = .Machine$integer.max) {
  h5 <- H5File$new(file, mode = "r")
  on.exit(h5$close_all())

  cells <- .read_index(h5, "obs")
  genes_for <- function(layer) {
    make.unique(.read_index(h5, if (layer == "raw") "raw/var" else "var"))
  }
  chunks <- NULL
  load_layer <- function(layer) {
    pieces <- .read_matrix(h5, layer, max_nnz = max_nnz, chunks = chunks)
    genes  <- genes_for(layer)
    first  <- 0
    for (k in seq_along(pieces)) {
      n <- ncol(pieces[[k]])
      dimnames(pieces[[k]]) <- list(genes, cells[first + seq_len(n)])
      first <- first + n
    }
    pieces
  }

  counts <- load_layer(counts_layer)
  obs    <- .read_df(h5, "obs", cells)
  if (length(counts) == 1) {
    seu <- CreateSeuratObject(counts = counts[[1]], meta.data = obs, assay = assay,
                              project = project, min.cells = 0, min.features = 0)
  } else {
    seu <- CreateSeuratObject(counts = CreateAssay5Object(counts = counts), meta.data = obs,
                              assay = assay, project = project)
  }

  # Normalized values (e.g. scanpy's log1p X when counts live in layers/counts),
  # split at the same cells as the counts.
  if (!is.null(data_layer)) {
    n_per <- vapply(counts, ncol, numeric(1))
    chunks <- Map(function(a, b) c(a, b), cumsum(n_per) - n_per + 1, cumsum(n_per))
    dat <- load_layer(data_layer)
    if (!identical(rownames(dat[[1]]), rownames(seu))) {
      stop("'", data_layer, "' has different genes than '", counts_layer, "'")
    }
    data_names <- if (length(dat) == 1) "data" else paste0("data.", seq_along(dat))
    for (k in seq_along(dat)) LayerData(seu, layer = data_names[k]) <- dat[[k]]
  }

  # Gene metadata (only when the counts matrix uses the main var table).
  if (counts_layer != "raw") {
    var_df <- .read_df(h5, "var", rownames(seu))
    if (ncol(var_df) > 0) seu[[assay]] <- AddMetaData(seu[[assay]], var_df)
  }

  # Embeddings: obsm/X_pca -> "pca", obsm/X_umap -> "umap", etc.
  if (h5$exists("obsm")) {
    for (key in names(h5[["obsm"]])) {
      node <- h5[["obsm"]][[key]]
      if (!inherits(node, "H5D")) next                  # skip dataframe-style entries
      emb <- t(node[, , drop = FALSE])                   # back to cells x dims
      if (nrow(emb) != length(cells)) next
      name <- tolower(sub("^X_", "", key))
      rownames(emb) <- cells
      colnames(emb) <- paste0(name, "_", seq_len(ncol(emb)))
      seu[[name]] <- CreateDimReducObject(embeddings = emb, key = paste0(name, "_"),
                                          assay = assay)
    }
  }

  seu
}
