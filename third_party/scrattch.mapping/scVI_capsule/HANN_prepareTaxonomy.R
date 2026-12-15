# Modified from scrattch.mapping (R/HANN_prepareTaxonomy.R, commit d722c0c), (c) Allen Institute, licensed under GPL-3.
# Changed for the HY-EA analyses (Kim et al.), 2023-2026. See third_party/README.md and third_party/LICENSE.
#' run_prepareTaxonomy_from_adata : call prepareTaxonomy() from h5ad file
#'
#' @param adata               anndata (default: genes x cells)
#' @param cl.df               cluster level dataframe
#' @param AIT.str             directory name of taxonomy
#' @param taxonomy.dir        path to directory containing taxonomy directory
#' @param cl.hierarchy = c('root', 'Level1_label', 'Level2_label', 'cl')
#' @param genes_by_cells = TRUE
#' 
#' @export
run_prepareTaxonomy_from_adata <- function(adata, cl.df, AIT.str, taxonomy.dir, mc.cores=30, 
                                           cl.hierarchy = c('root', 'Level1_label', 'Level2_label', 'cl'), 
                                           genes_by_cells=TRUE) {
    # Load metadata from anndata
    if (genes_by_cells) {
        norm.dat = adata$X
        rownames(norm.dat) = adata$obs_names
        colnames(norm.dat) = adata$var_names
        cl = adata$var$cl
        names(cl) = adata$var_names
    } else {
        norm.dat = t(adata$X)
        rownames(norm.dat) = adata$var_names
        colnames(norm.dat) = adata$obs_names
        cl = adata$obs$cl
        names(cl) = adata$obs_names
    }

    # Prepare taxonomy
    AIT.dir = prepareTaxonomy(count=norm.dat, cl=cl, cl.df=cl.df, cl.hierarchy=cl.hierarchy,
                              AIT.str=AIT.str, taxonomy.dir=taxonomy.dir, mc.cores=mc.cores)
    print(paste0("Taxonomy is ready in", AIT.dir))
}


#' run_prepareTaxonomy : call prepareTaxonomy() from h5ad file
#'
#' @param h5adFN     filename of anndata
#' @param big.dat.FN filename of count matrix in parquet format, if available
#'                   (default=NULL)
#' @export
run_prepareTaxonomy <- function( h5adFN, big.dat.FN=NULL ) {
    adata = read_h5ad(h5adFN)
    norm.dat = t(adata$X)
    rownames(norm.dat) = adata$var_names
    colnames(norm.dat) = adata$obs_names
    cl = adata$uns[['HANN']]$cl
    names(cl) = adata$obs_names

    if (is.null(big.dat.FN)) big.dat=NULL
    else load(big.dat.FN)

    AIT.dir = prepareTaxonomy ( count = norm.dat,
                                cl    = cl,
                                cl.df = adata$uns[['HANN']]$cl.df,
                                cl.hierarchy = adata$uns[['HANN']]$cl.hierarchy,
                                AIT.str      = adata$uns[['taxonomyName']],
                                taxonomy.dir = adata$uns[['taxonomyDir']],
                                big.dat = big.dat )
    print(paste0("Taxonomy is ready in", AIT.dir))
}


#' Prepare taxonomy for optimized tree mapping
#'
#' This function writes an anndata object in the correct format for all downstream mapping algoriths.
#'
#' @param counts count[gene x cell]
#' @param cl assigned cluster
#' @param cl.df.users cluster annotation 
#' @param cl.hierarchy : hierarhcy in clusters : cluster(cl)/subclass_label/neighborhood/root
#' @param AIT.str taxonomy id
#' @param taxonomy.dir Output directly to write h5ad file
#'
#' @import patchseqtools
#' @import scrattch.hicat
#'
#' @return A copy of the anndata object that is also written to disk
#'
#' @export
prepareTaxonomy <- function(count, cl, cl.df.users, cl.hierarchy, 
                            AIT.str, taxonomy.dir="/results/Taxonomies/",
                            big.dat=NULL, h5ad_out=FALSE, mc.cores=30) {
    ## Define reference-taxonomy folder and filenames
    AIT.dir = file.path(taxonomy.dir, AIT.str)
    if (!file.exists(AIT.dir)) dir.create(AIT.dir, recursive=TRUE)
    de.dir  = file.path(AIT.dir, "de_parquet")
    sum.dir = file.path(AIT.dir, "de_summary")
    dat.dir = file.path(AIT.dir, "data_parquet")
    h5ad.FN = file.path(AIT.dir, paste0(AIT.str, ".h5ad"))
    pairs.FN = file.path(AIT.dir, "pairs.parquet")
    cl.bin.FN = file.path(AIT.dir, "cl.bin.rda")


    ## Convert norm.data matrix to big.dat in parquet, if big.dat is not available (default)
    if (is.null(big.dat)) {
        # Create parquet
        count = count[, sample_cells(cl, 200)]
        cl = cl[colnames(count)]
        count.sparse = as(count, 'sparseMatrix')
        big.dat=convert_big.dat_parquet(count.sparse,  dir=dat.dir)
        save(big.dat, file=file.path(AIT.dir, "big.dat.rda"))

        # Free memory
        rm(count)
        rm(count.sparse)
        gc()
    } else {
        save(big.dat, file=file.path(AIT.dir, "big.dat.rda"))
    } 

    ## cluster stat
    cl.stats = get_cl_stats_big(big.dat, cl=cl, stats=c("means","present","sqr_means"), mc.cores=mc.cores)
    cl.means = cl.stats$means
    cl.df = rearrange_cl.df(cl.df.users, cl.hierarchy) 

    save(cl.stats, file=file.path(AIT.dir, "cl.stats.big.rda"))
    save(cl.means, file=file.path(AIT.dir, "cl.means.rda"))
    save(cl.df, file=file.path(AIT.dir, "cl.df.rda"))

    # Free memory
    rm(big.dat)
    rm(cl.means)
    rm(cl.df.users)
    rm(cl.df)
    rm(cl.hierarchy)
    gc()

    ## calculate all-pairwise DE genes 
    if (file.exists(de.dir)) system(paste0("rm -r ", de.dir))
    if (file.exists(sum.dir)) system(paste0("rm -r ", sum.dir))

    de.result = prep_parquet_de_all_pairs(norm.dat=NULL, cl=cl, cl.bin=NULL, mc.cores=mc.cores, 
                    pairs.fn=pairs.FN,  cl.bin.fn=cl.bin.FN, cl.means=cl.stats$means, 
                    cl.present=cl.stats$present, cl.sqr.means=cl.stats$sqr_means, 
                    out.dir=de.dir, summary.dir=sum.dir)

    # Free memory
    rm(de.result)
    gc()
    return(AIT.dir) 
}


#' Rearrange cl.df to internal format labels
#'
#' This function writes an anndata object in the correct format for all downstream mapping algoriths.
#'
#' @param cl.df (cluster level dataframe)
#' @param cl.hierarchy (column names for cluster levels)
#' @return A copy of the anndata object that is also written to disk
#'
#' @export
rearrange_cl.df <- function (cl.df, cl.hierarchy) {
   nlevel=length(cl.hierarchy)
   if (nlevel==2) {
      hier_label = c('root', 'cl')
      cl         = cl.df[, cl.hierarchy[2]]
      cluster_id = cl
      df = data.frame(cl, cluster_id)
   }
   if (nlevel==3) {
      hier_label  = c('root', 'class_label', 'cl')
      class_label = cl.df[, cl.hierarchy[2]]
      cl          = cl.df[, cl.hierarchy[3]]
      cluster_id  = cl
      df = data.frame(cl, cluster_id, subclass_label)
   }
   if (nlevel==4) {
      hier_label = c('root', 'class_label', 'subclass_label', 'cl')
      class_label    = cl.df[, cl.hierarchy[2]]
      subclass_label = cl.df[, cl.hierarchy[3]]
      cl             = cl.df[, cl.hierarchy[4]]
      cluster_id = cl
      df = data.frame(cl, cluster_id, subclass_label, class_label)
   }
   library(dplyr)
   rownames(df) = df$cl

   return(df)
}

