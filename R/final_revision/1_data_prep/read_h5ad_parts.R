# Read pieces of an .h5ad with hdf5r, without loading the whole file.
# h5 <- hdf5r::H5File$new("adata.h5ad", "r") ... h5$close_all()

# Like hdf5r::h5attr(), but returns an empty vector for empty attributes
# (some HDF5 builds fail on them with "H5Aread(): null attribute buffer")
h5attr_safe <- function(obj, name) {
  a <- obj$attr_open(name)
  on.exit(a$close())
  if (a$get_space()$get_simple_extent_npoints() == 0) return(character(0))
  a$read()
}

h5ad_enc <- function(x) if (x$attr_exists("encoding-type")) h5attr_safe(x, "encoding-type") else ""

# Print what is stored where in the file (shapes and types only; no data is loaded).
# Shapes are in anndata order (cells x ...). Increase max_depth to see deeper into uns.
h5ad_overview <- function(h5, path = NULL, max_depth = 3) {
  type_name <- function(ds) {
    cl <- as.integer(ds$get_type()$get_class())
    c("int", "float", "time", "string", "bits", "opaque", "compound", "ref", "bool", "vlen", "array")[cl + 1]
  }
  show <- function(x, name, depth) {
    pad <- strrep("  ", depth)
    enc <- h5ad_enc(x)
    if (inherits(x, "H5D")) {
      d <- rev(x$dims)
      desc <- if (length(d) == 0 || prod(d) == 1) {        # scalar: show its value
        v <- x$read(); if (is.character(v)) v <- dQuote(v, FALSE); paste("=", format(v))
      } else paste(d, collapse = " x ")
      cat(sprintf("%-34s %-8s %s\n", paste0(pad, name), type_name(x), desc))
    } else if (enc == "dataframe") {
      cols <- h5attr_safe(x, "column-order")
      n <- x[[h5attr_safe(x, "_index")]]$dims
      cat(sprintf("%-34s %-8s %d rows; %s\n", paste0(pad, name), "table", n,
                  if (length(cols)) paste("columns:", paste(cols, collapse = ", ")) else "no columns"))
    } else if (enc %in% c("csr_matrix", "csc_matrix")) {
      cat(sprintf("%-34s %-8s %s, %s non-zeros\n", paste0(pad, name), "sparse",
                  paste(h5attr_safe(x, "shape"), collapse = " x "),
                  format(x[["data"]]$dims, big.mark = ",")))
    } else if (enc %in% c("categorical", "nullable-integer", "nullable-boolean", "nullable-string-array")) {
      n <- if (enc == "categorical") x[["codes"]]$dims else x[["values"]]$dims
      cat(sprintf("%-34s %-8s %d\n", paste0(pad, name), enc, n))
    } else {                                              # dict / raw / plain group
      kids <- names(x)
      cat(sprintf("%s%s/%s\n", pad, name, if (!length(kids)) "  (empty)"
                  else if (depth >= max_depth) sprintf("  (%d items)", length(kids)) else ""))
      if (depth < max_depth) for (k in kids) show(x[[k]], k, depth + 1)
    }
  }
  root <- if (is.null(path)) h5 else h5[[path]]
  for (k in names(root)) show(root[[k]], k, 0)
  invisible(NULL)
}

# Read any element (e.g. "obsm/X_scVI", "uns", "uns/neighbors", "raw/var", "varm/PCs")
# into R: arrays -> vector/matrix (rows = cells for obsm), tables -> data.frame,
# categoricals -> factor, sparse -> dgCMatrix (anndata orientation), dicts -> named list.
read_h5ad_elem <- function(h5, path) {
  x   <- if (is.character(path)) h5[[path]] else path
  enc <- h5ad_enc(x)
  if (inherits(x, "H5D")) {
    v <- x$read()
    if (length(dim(v)) >= 2) v <- aperm(v)                # hdf5r reverses dims; restore anndata order
    return(v)
  }
  switch(enc,
    dataframe   = read_h5ad_df(h5, x),
    categorical = {                                       # 0-based codes + category labels
      codes <- x[["codes"]]$read()
      codes[codes < 0] <- NA                              # -1 means missing
      cats  <- x[["categories"]]$read()
      factor(cats[codes + 1L], levels = cats,
             ordered = isTRUE(as.logical(h5attr_safe(x, "ordered"))))
    },
    "nullable-integer" = , "nullable-boolean" = , "nullable-string-array" = {
      v <- x[["values"]]$read()                           # TRUE in mask = NA
      v[x[["mask"]]$read()] <- NA
      v
    },
    csr_matrix = , csc_matrix = {
      if (x[["data"]]$dims >= 2^31) stop("too many non-zeros for a dgCMatrix; use read_h5ad_subset()")
      shp <- h5attr_safe(x, "shape")
      i <- x[["indices"]]$read(); p <- x[["indptr"]]$read(); v <- x[["data"]]$read()
      if (enc == "csr_matrix") Matrix::t(Matrix::sparseMatrix(i = i, p = p, x = v, dims = rev(shp), index1 = FALSE))
      else Matrix::sparseMatrix(i = i, p = p, x = v, dims = shp, index1 = FALSE)
    },
    raw = , anndata = stop("read the parts separately, e.g. \"raw/var\" or read_h5ad_subset(h5, cells, path = \"raw/X\")"),
    sapply(names(x), function(k) read_h5ad_elem(h5, x[[k]]), simplify = FALSE)   # dict / plain group
  )
}

# obsm / varm entry with cell (or gene) names attached as rownames
read_h5ad_obsm <- function(h5, key, slot = c("obsm", "varm")) {
  slot <- match.arg(slot)
  v <- read_h5ad_elem(h5, paste0(slot, "/", key))
  if (is.null(dim(v))) v <- matrix(v, ncol = 1)
  grp <- h5[[if (slot == "obsm") "obs" else "var"]]
  rownames(v) <- grp[[h5attr_safe(grp, "_index")]]$read()
  v
}

# A table (obs, var, raw/var, or a table stored in obsm/uns) as a data.frame,
# rownames = cell / gene names
read_h5ad_df <- function(h5, path = "obs") {
  grp <- if (is.character(path)) h5[[path]] else path
  ids <- grp[[h5attr_safe(grp, "_index")]]$read()
  if (anyDuplicated(ids)) warning("duplicate row names; made unique")
  df <- data.frame(row.names = make.unique(ids))
  for (nm in h5attr_safe(grp, "column-order")) df[[nm]] <- read_h5ad_elem(h5, grp[[nm]])
  df
}

# Whole X (or e.g. "layers/counts", "raw/X") as a genes x cells matrix with dimnames.
# Only for matrices with < 2^31 non-zeros that fit in memory; otherwise use read_h5ad_subset().
read_h5ad_matrix <- function(h5, path = "X") {
  X <- h5[[path]]
  if (inherits(X, "H5D")) {
    m <- X$read()                                        # hdf5r reverses dims -> already genes x cells
  } else {
    enc <- h5attr_safe(X, "encoding-type")               # "csr_matrix" or "csc_matrix"
    shp <- h5attr_safe(X, "shape")                       # c(n_cells, n_genes)
    if (X[["data"]]$dims >= 2^31) stop(path, " has ", X[["data"]]$dims,
                                       " non-zeros, too many for a dgCMatrix; use read_h5ad_subset()")
    i <- X[["indices"]]$read(); p <- X[["indptr"]]$read(); x <- X[["data"]]$read()
    if (enc == "csr_matrix") {
      # CSR cells x genes has exactly the memory layout of CSC genes x cells
      m <- Matrix::sparseMatrix(i = i, p = p, x = x, dims = rev(shp), index1 = FALSE)
    } else {
      m <- Matrix::t(Matrix::sparseMatrix(i = i, p = p, x = x, dims = shp, index1 = FALSE))
    }
  }
  var_grp <- if (startsWith(path, "raw/")) h5[["raw/var"]] else h5[["var"]]
  obs_grp <- h5[["obs"]]
  dimnames(m) <- list(var_grp[[h5attr_safe(var_grp, "_index")]]$read(),
                      obs_grp[[h5attr_safe(obs_grp, "_index")]]$read())
  m
}

# Selected cells (and optionally genes) from a CSR-encoded X, reading only those cells
# from disk. cells / genes: positions or names. Returns a genes x cells dgCMatrix.
read_h5ad_subset <- function(h5, cells, genes = NULL, path = "X", block_nnz = 2e7) {
  X <- h5[[path]]
  if (!inherits(X, "H5Group") || h5attr_safe(X, "encoding-type") != "csr_matrix")
    stop(path, " is not a CSR sparse matrix")
  obs <- h5[["obs"]]
  var <- if (startsWith(path, "raw/")) h5[["raw/var"]] else h5[["var"]]
  cell_ids <- obs[[h5attr_safe(obs, "_index")]]$read()
  gene_ids <- var[[h5attr_safe(var, "_index")]]$read()
  if (is.character(cells)) cells <- match(cells, cell_ids)
  genes <- if (is.null(genes)) seq_along(gene_ids)
           else if (is.character(genes)) match(genes, gene_ids) else genes
  if (anyNA(cells) || anyNA(genes)) stop("some requested cells or genes are not in the file")

  p   <- as.numeric(X[["indptr"]]$read())                # 0-based offsets; can exceed 2^31
  row <- integer(length(gene_ids)); row[genes] <- seq_along(genes)   # gene -> output row, 0 = drop
  ord <- order(cells); sc <- cells[ord]
  nnz <- p[sc + 1] - p[sc]

  # one read per run of consecutive cells, capped at ~block_nnz entries to bound memory
  start <- c(TRUE, diff(sc) != 1)
  acc <- 0
  for (k in seq_along(sc)) {
    if (!start[k] && acc + nnz[k] > block_nnz) start[k] <- TRUE
    acc <- if (start[k]) nnz[k] else acc + nnz[k]
  }
  blocks <- split(seq_along(sc), cumsum(start))

  ind <- X[["indices"]]; dat <- X[["data"]]
  I <- J <- V <- vector("list", length(blocks))
  for (b in seq_along(blocks)) {
    k <- blocks[[b]]
    from <- p[sc[k[1]]] + 1; to <- p[sc[k[length(k)]] + 1]
    if (to < from) next                                  # all cells in block are empty
    gi   <- row[ind[from:to] + 1]
    keep <- gi > 0
    I[[b]] <- gi[keep]
    J[[b]] <- rep(ord[k], nnz[k])[keep]
    V[[b]] <- dat[from:to][keep]
  }
  m <- Matrix::sparseMatrix(i = unlist(I), j = unlist(J), x = as.numeric(unlist(V)),
                            dims = c(length(genes), length(cells)))
  dimnames(m) <- list(gene_ids[genes], cell_ids[cells])
  m
}
