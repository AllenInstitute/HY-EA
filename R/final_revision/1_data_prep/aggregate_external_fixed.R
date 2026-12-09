fpath.ext <- file.path(fpath_out_new,"Data/external")
genes.scVI <- intersect(genes.ref,genes.Beh_Mul)

# (MOI, fname.ext and dataset.new unchanged from your script)

# Subset genes but keep full-transcriptome nCount_RNA / nFeature_RNA
# (subset(features=) recomputes them on the kept genes for v3 objects only)
subset_genes <- function(o, genes) {
  qc <- o@meta.data[, c("nCount_RNA", "nFeature_RNA")]
  o <- subset(o, features = genes)
  o$nCount_RNA   <- qc[Cells(o), "nCount_RNA"]
  o$nFeature_RNA <- qc[Cells(o), "nFeature_RNA"]
  o
}

results <- list()
for (i in 1:length(fname.ext)) {
  temp.data <- readRDS(paste0(fpath.ext,"/",fname.ext[i],".rds"))
  setnames(temp.data@meta.data,
           c('WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
             'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
             'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id'),
           c('HANN_AIT21_best.cl','HANN_AIT21_prob','HANN_AIT21_avg.cor','HANN_AIT21_cor.zscore',
             'HANN_AIT21_class_id_label','HANN_AIT21_subclass_id_label','HANN_AIT21_supertype_id_label','HANN_AIT21_cluster_id_label',
             'HANN_AIT21_class_id','HANN_AIT21_subclass_id','HANN_AIT21_supertype_id','HANN_AIT21_cluster_id'))

  Idents(temp.data) <- "HANN_AIT21_class_id"
  temp.data <- subset(temp.data, idents = intersect(levels(temp.data),select.class.HY_EA))
  temp.data <- UpdateSeuratObject(temp.data)

  if (fname.ext[i] != dataset.new[i]) {
    temp.data$Dataset_new = dataset.new[i]
  } else {
    temp.data$Dataset_new = temp.data$Dataset
  }

  ## --- gene subsetting on raw RNA counts --------------------------------------
  DefaultAssay(temp.data) <- "RNA"                                   # never take genes from 'integrated'/'SCT'
  temp.data <- DietSeurat(temp.data, assays = "RNA", layers = "counts")
  if (inherits(temp.data[["RNA"]], "Assay5")) temp.data[["RNA"]] <- JoinLayers(temp.data[["RNA"]])
  cnt <- LayerData(temp.data, assay = "RNA", layer = "counts")
  if (is.null(cnt) || ncol(cnt) != ncol(temp.data)) stop(fname.ext[i], ": no raw RNA counts")
  if (any(cnt@x != round(cnt@x))) stop(fname.ext[i], ": RNA counts are not integers")
  temp.data$nCount_RNA   <- Matrix::colSums(cnt)                     # same definition for every dataset
  temp.data$nFeature_RNA <- Matrix::colSums(cnt > 0)

  GOI <- intersect(genes.scVI, rownames(cnt))
  message(fname.ext[i], ": ", length(GOI), " / ", length(genes.scVI), " genes.scVI present")
  if (length(GOI) == 0) stop(fname.ext[i], ": no gene names match genes.scVI (Ensembl IDs? upper case?)")
  temp.data <- subset_genes(temp.data, GOI)
  rm(cnt)
  ## ----------------------------------------------------------------------------

  results[[paste0("external.HY_EA_", i)]] <- temp.data
}

## --- one gene set shared by every external dataset ------------------------------
present <- sapply(results, function(o) genes.scVI %in% rownames(o[["RNA"]]))
rownames(present) <- genes.scVI; colnames(present) <- fname.ext
print(data.frame(dataset = fname.ext, n_genes = colSums(present), missing = colSums(!present)), row.names = FALSE)
genes.common <- genes.scVI[rowSums(present) == ncol(present)]
message("genes.scVI: ", length(genes.scVI), " | present in every external dataset: ", length(genes.common))
saveRDS(present, file.path(fpath_out_new, "Data/scVI_input/external_gene_presence.rds"))
results <- lapply(results, subset_genes, genes = genes.common)
