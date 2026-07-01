# See README.md for more details on inputs, outputs, how to run, etc.

#if (interactive()) options(error=recover);

library(Matrix)
library(anndata)
library(reticulate)

use_condaenv('hmapping')

source("/code/util.R")
source("/code/hmapping_util_cloud.R")


# Set model hyperparameters (Recommended instance: r5a.24xlarge/96Cores/768GB)
iter = 100
mc.cores = 50
blocksize = 50000
dist.method = 'cor'
subsample_pct = 0.9
topk = 1
div_thr = 3
top.n.genes = 15
n.group.genes = 3000

# WARNING: There may be a bug when setting this to FALSE; probably need to fix the
# way build_marker_index_tree_cl calls "load()" on "pre.train.list"... instead
# it should use the new correct_index_path() method
rebuild.index = TRUE

# Set parallelization flags
flag.serial=FALSE
flag.parallel=TRUE
flag.fuzzy=FALSE

# Load input file paths
query.dir = '/data/'
query.prefix = 'reference_scRNAseq_max_5_per_celltype_per_split'
marker.index.name = 'nlevel4_marker_index'

# Reference marker index
marker.index.prefix = '/data/HANN_kfold_index_max5'

# Load output directory
output.prefix = '/results/HANN_kfold_mapping_results'

# Load marker index to use (Optional: Builds new index if directory does not exist.)
query.mi.input.prefix = '/data/HANN_kfold_index_max5'

# Marker index output
query.mi.result.prefix = '/results/HANN-MarkerIndex-Query'

#################################################################################

# Kfolds cross validation (K=10)
for (index in c(0:9)) {
    marker.index.dir = paste0(marker.index.prefix, '_', index, '/')
    output.dir = paste0(output.prefix, '_', index, '/')
    query.mi.input.dir = paste0(query.mi.input.prefix, '_', index, '/')
    query.mi.result.dir = paste0(query.mi.result.prefix, '_', index, '/')
    file_name = paste0(query.dir, '/', query.prefix, '/', query.prefix, '_', index, '.h5ad')

    # Load query batch
    query.dat = read_h5ad(file_name)$X
    query.genes = rownames(query.dat)

    # Load marker index
    if (dir.exists(query.mi.input.dir)) {
        # Use existing marker index (Configuration 2)
        print(paste0('### Using query marker index from ', query.mi.input.dir))
        mi.fn = paste0(marker.index.name, '.rda')
        tax.fn = paste0('train.list.', marker.index.name, '.rda')

        # Load train.list
        train.list = load_hann_data(query.mi.input.dir, 'train\\.list\\..*.rda')
        train.list$MI_FN = file.path(query.mi.input.dir, mi.fn)
        train.list$TaxFN = file.path(query.mi.input.dir, tax.fn)

        # Load marker index
        marker_index = correct_index_path(index_FN=mi.fn, qdir=query.mi.input.dir)
    } else {
        # Create new marker index (Configuration 1)
        print(paste0('### Creating new query marker index...'))
        dir.create(query.mi.result.dir)

        # Clears out directory contents
        unlink(file.path(query.mi.result.dir, '*'), recursive = TRUE, force = TRUE)

        # Load reference data
        print(paste0('### Loading reference data...'))
        train.list = load_hann_data(marker.index.dir, 'train\\.list\\..*.rda')

        # Set marker index file name
        mi.fn = paste0(marker.index.name, '.rda')

        # Save taxonomy output path
        train.list$TaxFN = file.path(query.mi.result.dir, mi.fn)

        # Load marker index
        print(paste0('### Loading marker index...'))
        marker_index = correct_index_path(index_FN=mi.fn, qdir=marker.index.dir)

        # Check if all reference marker genes are present in query
        gdx = match(train.list$all.markers, query.genes)
        if (any(is.na(gdx))) {
            # Need to update index
            print("### Alert! Some marker genes are missing in your data")
            print(paste(sum(is.na(gdx)), 'genes are missing :'))
            print(head(train.list$all.markers[is.na(gdx)]))
            print("...")
            print(tail(train.list$all.markers[is.na(gdx)]))

            # Toggle whether to rebuild index or to use intersecting genes
            if (rebuild.index) {
                # Rebuild index
                print("### Rebuilding the marker genes and indices using only available genes.")
                pre.train.list = NA
                select.markers = intersect(train.list$all.markers, query.genes)
                train.list$cl.dat = train.list$cl.dat[select.markers,]
                train.list$select.markers = select.markers
            } else {
                # Use intersection
                print("### Using the subset of existing marker genes and indices.")
                pre.train.list = train.list
                select.markers = intersect(pre.train.list$all.markers, query.genes)
                train.list$cl.dat = pre.train.list$cl.dat[select.markers,]
                train.list$select.markers = select.markers
            }

            require(doMC)
            require(foreach)
            registerDoMC(cores=mc.cores)

            # Retrieve train marker index path
            output_file_path = file.path(query.mi.result.dir, marker.index.name)

            # Retrieve updated train.list object. (Side effect: saves marker_index to file.)
            train.list = build_marker_index_tree_cl(train.list, 
            pre.train.list=pre.train.list, 
            query.genes=query.genes,
            outdir=output_file_path,
            div_thr=div_thr, 
            subsample_pct=subsample_pct,
            top.n.genes=top.n.genes, 
            n.group.genes=n.group.genes, 
            mc.cores=mc.cores)

            # Save train.list
            query.mi.fn = file.path(query.mi.result.dir, paste0('train.list.', marker.index.name, '.rda'))
            save(train.list, file=query.mi.fn)
            print(paste0('### Saved rebuilt marker index: ', query.mi.fn))

            # Re-load train.list and marker_index variables from the marker index built from query data
            train.list = load_rdata(query.mi.fn)
            marker_index = correct_index_path(index_FN=paste0(marker.index.name, '.rda'), qdir=query.mi.result.dir)
        } else {
            # No changes necessary for index
            print("### All marker genes are in your data set.")
            print("### Precalculated marker genes and indices for hierarchical knn mapping will be  used.")
        }
        print("### Training Templates Are Ready for Query Data.\n")
    }

    # Create clean output directory
    dir.create(output.dir)
    unlink(file.path(output.dir, '*'), recursive = TRUE, force = TRUE)

    # Map kfold to taxonomy
    print("### Mapping on Training Templates")
    print(paste0("Started mapping ", file_name, " at: ", datetime()))

    # Map batch anndata
    query.dat.mapped = mapping_on_taxonomy(
        query.dat, 
        marker_index, 
        train.list, 
        blocksize=blocksize,
        mc.cores=mc.cores, 
        method=dist.method,
        iter=iter,
        topk=topk, 
        flag.serial=flag.serial, 
        flag.parallel=flag.parallel, 
        flag.fuzzy=flag.fuzzy
    )

    # Update metadata
    print("### Adding cluster related info")
    query.dat.mapped$cl.df = train.list$cl.df

    # Save batch results
    results.fn = file.path(output.dir, paste0('results.mapped.', index, '.rda'))
    save(query.dat.mapped, file=results.fn)
    print(paste0('### Results saved to ', results.fn))

    # Free memory
    rm(query.dat)
    rm(query.dat.mapped)
    gc()
    print(paste0("Finished mapping ", file_name, " at: ", datetime()))
}


