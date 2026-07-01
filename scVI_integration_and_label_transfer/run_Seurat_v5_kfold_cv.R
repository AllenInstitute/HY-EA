library(Seurat)
options(future.globals.maxSize = 1e12)
options(Seurat.object.assay.version = "v5")

library(anndata)
library(reticulate)
use_condaenv('hmapping')

library(foreach)
library(doParallel)

# source("/code/HANN_utils.R")
# source("/code/HANN_prepareTaxonomy.R")
source("/code/util.R")
source("/code/hmapping_util_cloud.R")


# Kfolds cross validation (K=10)
kfolds_df = data.frame('true_positive'=integer(), 'false_positive'=integer(), stringsAsFactors=TRUE)
for (index in c(0:9)) {
    indices = c(0:9)
    indices = indices[indices != index]
    print(paste0('Predicting batch ', index, ' using batches: { ', paste(indices, collapse=" "), ' }'))

    # Load reference batches
    print(paste0("Started loading reference at: ", datetime()))
    hann.reference = read_h5ad_batches_into_seurat_by_indices('/data/',  'reference_scRNAseq_max_5_per_celltype_per_split', indices, TRUE, 1)
    hann.reference[['RNA']] = JoinLayers(hann.reference[['RNA']])
    hann.reference = NormalizeData(hann.reference)
    hann.reference = FindVariableFeatures(hann.reference)
    hann.reference = ScaleData(hann.reference)
    print(paste0("Finished loading reference at: ", datetime()))

    # Load query
    print(paste0("Started loading query at: ", datetime()))
    hann.query = read_h5ad_into_seurat(paste0('/data/reference_scRNAseq_max_5_per_celltype_per_split/reference_scRNAseq_max_5_per_celltype_per_split_', index, '.h5ad'), TRUE)
    hann.query = NormalizeData(hann.query)
    hann.query = FindVariableFeatures(hann.query)
    hann.query = ScaleData(hann.query)
    print(paste0("Finished loading query at: ", datetime()))
    
    # Find anchors
    print(paste0("Started finding anchors at: ", datetime()))
    anchors <- FindTransferAnchors(reference = hann.reference, query = hann.query)
    print(paste0("Finished finding anchors at: ", datetime()))

    # Transfer labels
    print(paste0("Started transferring labels at: ", datetime()))
    predictions <- TransferData(anchorset = anchors, refdata = hann.reference$seurat_annotations)
    hann.query <- AddMetaData(object = hann.query, metadata = predictions)
    print(paste0("Finished transferring labels at: ", datetime()))

    # Compare predictions
    my_tab <- table(hann.query$predicted.id == hann.query$seurat_annotations)
    print(my_tab)
    kfolds_df[nrow(kfolds_df) + 1,] = list(my_tab['TRUE'][[1]], my_tab['FALSE'][[1]])
    
    # Free memory
    rm(hann.reference)
    rm(hann.query)
    rm(predictions)
    gc()
}
write.csv(kfolds_df, '/results/kfolds_cv_results.csv', quote=FALSE)
