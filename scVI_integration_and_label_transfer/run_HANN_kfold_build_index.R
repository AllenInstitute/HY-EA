# See README.md for more details on inputs, outputs, how to run, etc.

if (interactive()) options(error=recover);

source("/code/util.R")
source("/code/hmapping_util_cloud.R")

# Change these parameters as needed for the run
mapping.method <- 'hierarchy'  # 'hierarchy' or 'flat'
mc.cores <- 10 # Set to 10 for safe keeping
subsample_pct <- 0.9
nlevel <- 4
div_thr <- 3
top.n.genes <- 15
n.group.genes <- 3000

# where to find input data, and where to write output data
reference.dir <- '/data'
output.dir <- '/results/HANN_kfolds_indices_max5'

#################################################################

require(doMC)
require(foreach)
registerDoMC(cores=mc.cores)

dir.create(output.dir, recursive=TRUE)
unlink(file.path(output.dir, '*'), recursive = TRUE, force = TRUE)

# Kfolds cross validation (K=10)
for (index in c(0:9)) {
    kfold.reference.dir = paste0(reference.dir, '/HANN_kfold_taxonomy_max5_', index)
    kfold.output.dir = paste0(output.dir, '/index_', index)
    dir.create(kfold.output.dir, recursive = TRUE)

    if (mapping.method=="flat") {
        nlevel=2
    }
    if (is.na(subsample_pct)) {
        nlevel_str = paste0(nlevel, "_noboot") 
    } else {
        nlevel_str = nlevel
    }
    TaxFN = file.path(kfold.output.dir, paste0('train.list.nlevel', nlevel_str, '_marker_index.rda'))

    print("### Building Base Training Templates ...")
    pre.train.list = NA

    train.list = build_train_list(
        pre.train.list=NA, 
        query.genes=NA, 
        TrainDir=kfold.reference.dir, 
        TaxDir=NA, 
        prefix="", 
        nlevel=nlevel, 
        TaxFN=TaxFN
    )

    MI_str = paste0('nlevel', nlevel_str, '_marker_index')
    train.list = build_marker_index_tree_cl(
        train.list, 
        pre.train.list=pre.train.list, 
        query.genes=NA, 
        outdir=file.path(kfold.output.dir, MI_str), 
        div_thr=div_thr, 
        subsample_pct=subsample_pct, 
        top.n.genes=top.n.genes, 
        n.group.genes=n.group.genes, 
        mc.cores=mc.cores, 
        parallel.group.markers=TRUE, 
        parallel.train.dat=TRUE
    )
    save(train.list, file=train.list$TaxFN)

    print(paste0("### Base Training Templates ready: ", train.list$TaxFN))
}
