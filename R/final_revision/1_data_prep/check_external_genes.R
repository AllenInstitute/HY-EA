# Which external datasets does the gene subsetting affect? Run before (or instead of) the loop.
# Needs fpath.ext, fname.ext and genes.scVI from your script.
library(Seurat)
rna_genes <- list()
diag <- do.call(rbind, lapply(fname.ext, function(f) {
  o   <- suppressMessages(UpdateSeuratObject(readRDS(file.path(fpath.ext, paste0(f, ".rds")))))
  rna <- rownames(o[["RNA"]]); rna_genes[[f]] <<- rna
  miss <- setdiff(genes.scVI, rna)
  data.frame(dataset        = f,
             default_assay  = DefaultAssay(o),
             assays         = paste(Assays(o), collapse = "+"),
             RNA_class      = class(o[["RNA"]])[1],
             RNA_genes      = length(rna),
             GOI_as_coded   = length(intersect(genes.scVI, Features(o))),   # what your current code keeps
             GOI_from_RNA   = length(intersect(genes.scVI, rna)),           # what it should keep
             missing        = length(miss),
             case_mismatch  = sum(toupper(miss) %in% toupper(rna)),
             ensembl_ids    = sum(grepl("^ENSMUSG", rna)))
}))
diag$cut_by_default_assay <- diag$GOI_as_coded < diag$GOI_from_RNA
print(diag, row.names = FALSE)
cat("genes.scVI:", length(genes.scVI), "| present in every external dataset:",
    length(Reduce(intersect, c(list(genes.scVI), rna_genes))), "\n")
