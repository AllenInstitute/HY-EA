# library(Seurat)
options(future.globals.maxSize = 1e12)
# options(Seurat.object.assay.version = "v5")

library(anndata)
library(reticulate)
use_condaenv('hmapping')

library(foreach)
library(doParallel)

source("/code/HANN_utils.R")
source("/code/HANN_prepareTaxonomy.R")
source("/code/util.R")
source("/code/hmapping_util_cloud.R")


# Load cl.df and input data paths
load('/data/cl.AIT17.rda/cl.AIT17.rda') # cl.df
batch_srcdir = '/data/'
batch_prefix = 'reference_scRNAseq_max_5_per_celltype_per_split'
taxonomy.dir = '/results/HANN_kfolds_taxonomies_max5/'
mc.cores=30


# Kfolds cross validation (K=10)
for (index in c(0:9)) {
    # Retrieve indices
    print(paste0("Started kfold ", index, " at: ", datetime()))
    indices = c(0:9)
    indices = indices[indices != index]
    AIT.str = paste0('taxonomy_', index)
    print(paste0('Predicting batch ', index, ' using batches: { ', paste(indices, collapse=" "), ' }'))

    # Load reference batches
    print(paste0("Started loading reference at: ", datetime()))
    hann.reference = read_h5ad_batches_into_anndata_by_indices(batch_srcdir, batch_prefix, indices)
    print(paste0("Finished loading reference at: ", datetime()))

    # Build taxonomy
    print(paste0("Started building taxonomy at: ", datetime()))
    run_prepareTaxonomy_from_adata(hann.reference, cl.df, AIT.str, taxonomy.dir, mc.cores=mc.cores)
    print(paste0("Finished building taxonomy at: ", datetime()))

    # Free memory
    rm(hann.reference)
    gc()

    print(paste0("Finished kfold ", index, " at: ", datetime()))
}
