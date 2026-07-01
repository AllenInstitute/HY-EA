library(Seurat)
options(future.globals.maxSize = 1e12)
# options(Seurat.object.assay.version = "v3")

library(anndata)
library(reticulate)
use_condaenv('hmapping')

library(foreach)
library(doParallel)

# source("/code/HANN_utils.R")
# source("/code/HANN_prepareTaxonomy.R")
source("/code/util.R")
source("/code/hmapping_util_cloud.R")


dir_path = '/data'
prefix = 'Integration_Dense_Datasets'
file_names = list.files(paste0(dir_path, '/', prefix))
outdir = '/results/integration_results/'
dir.create(outdir, recursive = TRUE)

# Kfolds cross validation (K=10)
kfolds_df = data.frame('true_positive'=integer(), 'false_positive'=integer(), stringsAsFactors=TRUE)
for (file_name in file_names) {
    ref_file_names = file_names
    ref_file_names = ref_file_names[ref_file_names != file_name]
    print(paste0('Predicting batch ', file_name, ' using batches: { ', paste(ref_file_names, collapse=" "), ' }'))

    # Load query
    print(paste0("Started loading query at: ", datetime()))
    hann.query = read_h5ad_into_seurat(paste0(dir_path, '/', prefix, '/', file_name), TRUE, 'gt_cl')
    print(paste0("Finished loading query at: ", datetime()))

    # Preprocess query
    print(paste0("Started preprocessing query at: ", datetime()))
    hann.query = NormalizeData(hann.query)
    hann.query = FindVariableFeatures(hann.query)
    hann.query = ScaleData(hann.query)
    print(paste0("Finished preprocessing query at: ", datetime()))

    # Load reference batches
    print(paste0("Started loading reference at: ", datetime()))
    hann.reference = read_h5ad_batches_by_file_names_into_list_of_preprocessed_seurat_objects(dir_path, prefix, ref_file_names, TRUE, 'gt_cl', 1)
    print(paste0("Finished loading reference at: ", datetime()))
    print(hann.reference)

    # Find integration anchors
    print(paste0("Started finding integration anchors at: ", datetime()))
    hann.reference <- FindIntegrationAnchors(object.list = hann.reference, dims = 1:30)
    print(paste0("Finished finding integration anchors at: ", datetime()))

    # Integrate data
    print(paste0("Started integrating data at: ", datetime()))
    hann.reference <- IntegrateData(anchorset = hann.reference, dims = 1:30)
    DefaultAssay(hann.reference) <- "integrated"
    print(paste0("Finished integrating data at: ", datetime()))

    # Find anchors
    print(paste0("Started finding anchors at: ", datetime()))
    anchors <- FindTransferAnchors(reference = hann.reference, query = hann.query)
    print(paste0("Finished finding anchors at: ", datetime()))

    # Transfer labels
    print(paste0("Started transferring labels at: ", datetime()))
    predictions <- TransferData(anchorset = anchors, refdata = as.factor(hann.reference$seurat_annotations))
    hann.query <- AddMetaData(object = hann.query, metadata = predictions)
    print(paste0("Finished transferring labels at: ", datetime()))

    # Compare predictions
    my_tab <- table(as.factor(hann.query$predicted.id) == as.factor(hann.query$seurat_annotations))
    print(my_tab)
    df[nrow(df) + 1, ] = list(my_tab['TRUE'][[1]], my_tab['FALSE'][[1]])

    # Free memory
    rm(hann.reference)
    rm(hann.query)
    rm(predictions)
    gc()

    # Save predictions
    predictions_df = data.frame(as.factor(hann.query$seurat_annotations), as.factor(hann.query$predicted.id))
    names(predictions_df) <- c("HANN_prediction", "seurat_prediction")
    write.csv(predictions_df, paste0(outdir, file_name, '_predictions_df.csv'), quote=FALSE)
}
write.csv(df, paste0(outdir, 'integration_cv_results.csv'), quote=FALSE)
