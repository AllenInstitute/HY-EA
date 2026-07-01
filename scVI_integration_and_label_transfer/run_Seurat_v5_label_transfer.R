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

# read_h5ad_into_seurat <- function(file_path, add_celltype_annotations=FALSE)
reference_path = '/data/Label_Transfer_Dense_Datasets/HEAD.ref.h5ad'
query_path = '/data/Label_Transfer_Dense_Datasets/HEAD.query.h5ad'

# Load reference batches
print(paste0("Started loading reference at: ", datetime()))
hann.reference = read_h5ad_into_seurat(reference_path, TRUE)
# hann.reference[['RNA']] = JoinLayers(hann.reference[['RNA']])
hann.reference = NormalizeData(hann.reference)
hann.reference = FindVariableFeatures(hann.reference)
hann.reference = ScaleData(hann.reference)
print(paste0("Finished loading reference at: ", datetime()))

# Load query
print(paste0("Started loading query at: ", datetime()))
hann.query = read_h5ad_into_seurat(query_path, TRUE)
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
results_df = data.frame('true_positive'=integer(), 'false_positive'=integer(), stringsAsFactors=TRUE)
my_tab <- table(hann.query$predicted.id == hann.query$seurat_annotations)
print(my_tab)
results_df[nrow(results_df) + 1, ] = list(my_tab['TRUE'][[1]], my_tab['FALSE'][[1]])

# Save predictions
predictions_df = data.frame(hann.query$seurat_annotations, hann.query$predicted.id)
names(predictions_df) <- c("HANN_prediction", "seurat_prediction")
# predictions_df = data.frame(colnames(hann.query), hann.query$seurat_annotations, hann.query$predicted.id)
# names(predictions_df) <- c("sample_id", "HANN_prediction", "seurat_prediction")

# Free memory
rm(hann.reference)
rm(hann.query)
rm(predictions)
gc()

# Save results
write.csv(results_df, '/results/results_df.csv', quote=FALSE)
write.csv(predictions_df, '/results/predictions_df.csv', quote=FALSE)
