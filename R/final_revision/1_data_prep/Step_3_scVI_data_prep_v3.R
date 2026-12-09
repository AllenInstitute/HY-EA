# Behavior + Multiome
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_F.HY_EA.rda"))
MOI = c('load_name','roi_d','sex','tech','Exp_condition_F','nCount_RNA','nFeature_RNA','percent.mt',
        'HANN_AIT21_best.cl','HANN_AIT21_prob','HANN_AIT21_avg.cor','HANN_AIT21_cor.zscore',
        'HANN_AIT21_class_id_label','HANN_AIT21_subclass_id_label','HANN_AIT21_supertype_id_label','HANN_AIT21_cluster_id_label',
        'HANN_AIT21_class_id','HANN_AIT21_subclass_id','HANN_AIT21_supertype_id','HANN_AIT21_cluster_id')

Idents(Neuron_F.HY_EA) <- "roi_d"
temp.data <- subset(Neuron_F.HY_EA, idents = c("ROI-1","ROI-2"))
temp.data <- JoinLayers(temp.data, assay="RNA")
counts <- GetAssayData(temp.data, assay="RNA", layer="counts")
adata_1 <- anndata::AnnData(X = Matrix::t(counts),obs = temp.data@meta.data[,MOI])

temp.data <- subset(Neuron_F.HY_EA, idents = c("ROI-3","ROI-4"))
temp.data <- JoinLayers(temp.data, assay="RNA")
counts <- GetAssayData(temp.data, assay="RNA", layer="counts")
adata_2 <- anndata::AnnData(X = Matrix::t(counts),obs = temp.data@meta.data[,MOI])
rm(temp.data,counts); gc()

adata = anndata::concat(list(adata_1,adata_2), join='inner', merge='same')
adata$obs$Dataset <- factor(rep("Beh_Multiome", adata$n_obs))
table(adata$obs['tech']); table(adata$obs['Dataset'])

anndata::write_h5ad(adata,paste0(fpath_out_new,"/Data/scVI_input/Multiome_behavior_HY_EA.h5ad"))
rm(adata,adata_1,adata_2)

#####################################################################################
# AIT_21 (ref)
fpath_in <- c("path/to/IntegrativeClustering/WholeBrain/QCed/ALL")   # NOTE: folder with the AIT21 10x v2/v3 raw-count .h5ad files
fname_in <- c("AIT21_10Xv2.rawcount.h5ad","AIT21_10Xv3.rawcount.h5ad")
fname_out <- c("AIT21_HY_EA_v2.h5ad","AIT21_HY_EA_v3.h5ad")
ref.sample_id = anno.df.all$sample_id[anno.df.all$class_id %in% select.class.HY_EA]

for (i in 1:length(fname_in)) {
  rdata = anndata::read_h5ad(file.path(fpath_in,fname_in[i]))
  rdata.obs = rdata$obs
  rdata.obs$sample_id <- rownames(rdata$obs)
  rdata.sel.sample_id = rdata.obs %>% filter(sample_id %in% ref.sample_id) %>% pull(sample_id)
  
  rdata = rdata[match(rdata.sel.sample_id, rdata$obs_names),]
  dim(rdata)
  anndata::write_h5ad(rdata, file=paste0(fpath_out_new,"/Data/scVI_input/",fname_out[i]))
  rm(rdata)
}
rdata.10xv2 = anndata::read_h5ad(paste0(fpath_out_new,"/Data/scVI_input/AIT21_HY_EA_v2.h5ad"))
rdata.10xv3 = anndata::read_h5ad(paste0(fpath_out_new,"/Data/scVI_input/AIT21_HY_EA_v3.h5ad"))
rdata.10xv2$obs$Dataset <- factor(rep("10xv2_ref", rdata.10xv2$n_obs))
rdata.10xv3$obs$Dataset <- factor(rep("10xv3_ref", rdata.10xv3$n_obs))

rdata = anndata::concat(list(rdata.10xv2, rdata.10xv3), join='inner', merge='same')
rdata$obs['tech'] = rdata$obs['method']
table(rdata$obs['tech']); table(rdata$obs['Dataset'])

anndata::write_h5ad(rdata, file=paste0(fpath_out_new,"/Data/scVI_input/AIT21_HY_EA.h5ad"))
rm(rdata.10xv2,rdata.10xv3,rdata)

#####################################################################################
# External (others)
fpath.ext <- file.path(fpath_out_new,"Data/external")
# hypoMap <- readRDS(file.path(fpath_out,"External data/RData/HypoMap.rds"))
# sample_id.hypoMap <- Cells(hypoMap)

MOI = c('Dataset','sex','tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'HANN_AIT21_best.cl','HANN_AIT21_prob','HANN_AIT21_avg.cor','HANN_AIT21_cor.zscore',
        'HANN_AIT21_class_id_label','HANN_AIT21_subclass_id_label','HANN_AIT21_supertype_id_label','HANN_AIT21_cluster_id_label',
        'HANN_AIT21_class_id','HANN_AIT21_subclass_id','HANN_AIT21_supertype_id','HANN_AIT21_cluster_id',
        'C2','C7','C25','C66','C185','C286','C465',
        'C2_named','C7_named','C25_named','C66_named','C185_named','C286_named','C465_named')
fname.ext <- c("Kim_VMH_2019","Liu_VMH_2021","Affinati10x_2021","Welch_BNST_2019",
               "Knoedler_BNST_2022","Knoedler_MeA_2022","Knoedler_POA_2022","Knoedler_VMH_2022",
               "Chen_MeA_2019","Xu_PVN_2020","OLeary_CEA_2022","Hrvatin_Preoptic_2020",
               "CampbellDropseq","ChenDropseq","Dowsett10xnuc","Flynn10x","KimDev10x",
               "LeeDropseq","Mickelsen10x","Moffit10x","Morris10x","Mousebrainorg10x",
               "RomanovDev10x","RossiDropseq","Rupp10x","Wen10x","wenDropseq")
dataset.new <- c("Kim_VMH_2019","Liu_VMH_2021","Affinati10x_2021","Welch_BNST_2019",
               "Knoedler_BNST_2022","Knoedler_MeA_2022","Knoedler_POA_2022","Knoedler_VMH_2022",
               "Chen_MeA_2019","Xu_PVN_2020","OLeary_CEA_2022","Hrvatin_Preoptic_2020",
               "HypoMap","HypoMap","HypoMap","HypoMap","HypoMap",
               "HypoMap","HypoMap","HypoMap","HypoMap","HypoMap",
               "HypoMap","HypoMap","Rupp10x","HypoMap","HypoMap")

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
  
  # sdx <- match(Cells(temp.data),sample_id.hypoMap) #length(which(is.na(sdx)==T))
  results[[paste0("external.HY_EA_", i)]] <- temp.data
}

external.HY_EA <- merge(x = results[[1]], y = results[-1])
# external.HY_EA <- JoinLayers(external.HY_EA, assay = "RNA")

ad <- anndata::AnnData(
  X = Matrix::t(external.HY_EA@assays$RNA@counts),
  obs = external.HY_EA@meta.data[,MOI])
anndata::write_h5ad(ad,paste0(fpath_out_new,"/Data/scVI_input/external_HY_EA.h5ad"))
rm(ad,external.HY_EA)

#############################################################################################
#(Optional) Find duplicated cell names across seurat objects in the results list
# 0. Sanity check: all elements are Seurat objects, and give them names if they have none
table(sapply(results, function(x) class(x)[1]))
if (is.null(names(results)) || any(names(results) == "")) {
  names(results) <- paste0("obj", seq_along(results))
}

# 1. One row per cell: which object it's in and its position in that object
cell_df <- do.call(rbind, lapply(names(results), function(n) {
  cn <- colnames(results[[n]])
  data.frame(object = n, index = seq_along(cn), cell = cn, stringsAsFactors = FALSE)
}))
nrow(cell_df)                                    # total cells across all 27 objects

# 2. Duplicates within a single object
within <- sapply(results, function(x) sum(duplicated(colnames(x))))
within[within > 0]                               # empty = no object has internal duplicates

# 3. Duplicates anywhere (within or across objects)
dup_names <- unique(cell_df$cell[duplicated(cell_df$cell)])
length(dup_names)                                # 0 = every cell name is unique across the list

dups <- cell_df[cell_df$cell %in% dup_names, ]
dups <- dups[order(dups$cell, dups$object), ]
head(dups, 20)                                   # each duplicated name, which object, and its column index

# 4. Per duplicated name: which objects it appears in
where <- aggregate(object ~ cell, dups, function(x) paste(x, collapse = ", "))
head(where, 20)

# 5. Per object: how many of its cells are duplicated elsewhere
per_obj <- data.frame(
  object   = names(results),
  n_cells  = sapply(results, ncol),
  n_dup    = as.vector(table(factor(dups$object, levels = names(results))))
)
per_obj$pct_dup <- round(100 * per_obj$n_dup / per_obj$n_cells, 2)
per_obj[per_obj$n_dup > 0, ]

#############################################################################################
# Merge
sc <- reticulate::import("scanpy")
exclude_genes = genes.IEGs
# mdata_name = "HY_EA.AIT21_F"
mdata_name = "HY_EA.AIT21_all"

dat.name = "F"; gname.scVI = "HVG";
# dat.name = "F"; gname.scVI = "marker";
# dat.name = "all"; gname.scVI = "HVG";
# dat.name = "all"; gname.scVI = "marker";

mdata = anndata::read_h5ad(paste0(fpath_out_new,"/Data/scVI_input/Multiome_behavior_HY_EA_",dat.name,".h5ad"))   # NOTE: line 24 saves this file without "_F" (Multiome_behavior_HY_EA.h5ad); see README
rdata = anndata::read_h5ad(paste0(fpath_out_new,"/Data/scVI_input/AIT21_HY_EA.h5ad"))
edata = anndata::read_h5ad(paste0(fpath_out_new,"/Data/scVI_input/external_HY_EA.h5ad"))
table(edata$obs['Dataset']); table(rdata$obs['Dataset']); table(mdata$obs['Dataset'])

adata = anndata::concat(list(rdata,mdata,edata), join='inner', merge='same')
rm(edata,rdata,mdata); invisible(gc())   # free the inputs before making the normalized copy
dim(adata); table(adata$obs$Dataset)

## ------------------------------------------------------------------------------
# (Case #1) subset w/ 6,000 HVGs from the whole merged dataset, excluding exclude_genes ---
genes = adata$var_names
not_found = setdiff(exclude_genes, genes)
if (length(not_found)) message(length(not_found), " of ", length(exclude_genes),
                               " excluded genes are not in the data (check spelling/species): ", paste(head(not_found, 20), collapse = ", "))
keep_genes = setdiff(genes, exclude_genes)          # keeps the original gene order
message("Choosing HVGs from ", length(keep_genes), " genes (", length(genes) - length(keep_genes), " excluded)")

# Same recipe as before (normalize -> log1p -> HVG), on a copy so adata keeps the raw
# counts scVI needs. Library sizes still use all genes; HVGs are ranked only among
# keep_genes. batch_key ranks genes by how many Datasets they are variable in.
adata_norm = adata$copy()
sc$pp$normalize_total(adata_norm, target_sum = 1e4)
sc$pp$log1p(adata_norm)
# inplace = FALSE on a view of keep_genes avoids another full copy of the matrix
hvg_stats = sc$pp$highly_variable_genes(adata_norm[, keep_genes], n_top_genes = 6000L,
                                        batch_key = "Dataset", inplace = FALSE)
rownames(hvg_stats) = keep_genes
hvg = keep_genes[hvg_stats$highly_variable]
stopifnot(length(hvg) == 6000, !any(hvg %in% exclude_genes))
write.csv(hvg_stats[hvg, ], paste0(fpath_out_new,"/Data/scVI_input/HY_EA.AIT21_",dat.name,".HVG_6000.csv"))   # NOTE: commented out in the cluster run; restored to save the 6,000 genes
rm(adata_norm); invisible(gc())

adata = adata[, hvg]$copy()              # raw counts, 6,000 HVGs only
dim(adata)
anndata::write_h5ad(adata,paste0(fpath_out_new,"/Data/scVI_input/HY_EA.AIT21_",dat.name,".",gname.scVI,".h5ad"))
rm(adata)

## ------------------------------------------------------------------------------
# (Case #2) subset w/ AIT marker genes   [NOTE: not part of the paper's run, so commented out here. To use it, set gname.scVI = "marker" and rerun lines 168-175 first (line 204 removes adata).]
# genes.marker <- as.matrix(read.csv("path/to/Taxonomies/AIT21.0_mouse/select.markers.common.csv",
#                                    header = T))
# genes.marker <- setdiff(genes.marker,exclude_genes)
# genes.marker <- intersect(genes.marker,adata$var_names)
# length(genes.marker)
# write.csv(genes.marker, paste0(fpath_out_new,"/Data/scVI_input/AIT21_markers_wo_IEGs.csv"))

# adata = adata[,genes.marker]$copy()              
# dim(adata)
# anndata::write_h5ad(adata,paste0(fpath_out_new,"/Data/scVI_input/HY_EA.AIT21_",dat.name,".",gname.scVI,".h5ad"))
# rm(adata)

