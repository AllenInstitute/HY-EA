library(hdf5r)

# Add a cells x k embedding to obsm/<key> of an existing .h5ad, in place.
# coords: numeric matrix with cell barcodes as rownames (any order).
add_obsm_h5ad <- function(path, coords, key = "X_umap") {
  stopifnot(!is.null(rownames(coords)), !anyDuplicated(rownames(coords)))

  f <- H5File$new(path, mode = "r+")
  on.exit(f$close_all())

  obs   <- f[["obs"]]
  cells <- obs[[h5attr(obs, "_index")]]$read()          # cell names, in file order

  i <- match(cells, rownames(coords))
  if (anyNA(i)) stop(sum(is.na(i)), " of ", length(cells), " cells have no coordinates")
  emb <- unname(coords[i, , drop = FALSE])
  storage.mode(emb) <- "double"
  stopifnot(all(is.finite(emb)))

  obsm <- f[["obsm"]]
  if (obsm$exists(key)) obsm$link_delete(key)           # allows re-running
  # hdf5r reverses dimensions, so write t(emb) to get shape (n_cells, k) in Python
  ds <- obsm$create_dataset(key, robj = t(emb), dtype = h5types$H5T_IEEE_F32LE,
                            chunk_dims = NULL)

  # anndata needs *scalar* string attributes; `h5attr(ds, ...) <- "array"` writes a
  # 1-element array instead, and anndata then refuses to open the file
  str_t <- H5T_STRING$new(type = "c", size = Inf)$set_cset("UTF-8")
  attrs <- c("encoding-type" = "array", "encoding-version" = "0.2.0")
  for (nm in names(attrs))
    ds$create_attr(nm, robj = attrs[[nm]], dtype = str_t, space = H5S$new("scalar"))
  invisible(path)
}
