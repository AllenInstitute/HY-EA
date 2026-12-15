# Generate Seurat & count objects
fpath.data <- c("path/to/ARC_LIMS_HEAD_Network_MTX-2163_mouse",   # NOTE: folders with the count matrices; set to your copies
                "path/to/ARC_LIMS_HEAD_Network_MTX-2163_mouse",
                "path/to/ARC_LIMS_RTX_Supplement_mouse/HEAD",
                "path/to/ARC_LIMS_RTX_Supplement_mouse/HEAD",
                "path/to/HEAD_Network/2026_09_08",
                "path/to/HEAD_Network/2026_09_22",
                "path/to/HEAD_Network/2026_09_25")
fname.mat <- c("ARC_LIMS_HEAD_Network_PAL_RNAonly_mat_240105.rda",
               "ARC_LIMS_HEAD_Network_STR_RNAonly_mat_240108.rda",
               "ARC_LIMS_RTX_HEADsup_PAL_RNAonly_mat_231012.rda",
               "ARC_LIMS_RTX_HEADsup_STR_RNAonly_mat_231012.rda",
               "2026_09_08_gex.h5ad","2026_09_22_gex.h5ad","2026_09_25_gex.h5ad")
fname.samp.dat <- c("ARC_LIMS_HEAD_Network_PAL_MTX-12023_RNAonly_samp.dat_240105.rda",
                    "ARC_LIMS_HEAD_Network_STR_RNAonly_samp.dat_240108.rda",
                    "ARC_LIMS_RTX_HEADsup_PAL_RNAonly_samp.dat_231012.rda",
                    "ARC_LIMS_RTX_HEADsup_STR_RNAonly_samp.dat_231012.rda")

############################################################################################################
num_cell = 0; num_cell_F = 0
for (i in 1:length(fname.mat)) {
  # i<-7
  if (i<5) {
    load(file.path(fpath.data[i],fname.mat[i]))
    load(file.path(fpath.data[i],fname.samp.dat[i]))
  } else {
    adata <- anndata::read_h5ad(file.path(fpath.data[i],fname.mat[i]))
    mat <- adata$X
    mat <- Matrix::t(mat)
    mat <- as(mat, "CsparseMatrix")
    samp.dat <- adata$obs
    rm(adata)
  }
  Cell.HY_EA <- CreateSeuratObject(mat)
  Cell.HY_EA$exclude2 <- samp.dat$exclude2
  Cell.HY_EA$doublet_score <- samp.dat$doublet_score
  Cell.HY_EA$roi <- samp.dat$roi
  Cell.HY_EA$method <- samp.dat$method
  Cell.HY_EA$cell_prep_type <- samp.dat$cell_prep_type
  Cell.HY_EA$sex <- samp.dat$sex
  Cell.HY_EA$age <- samp.dat$age
  Cell.HY_EA$external_donor_name <- samp.dat$external_donor_name
  Cell.HY_EA$organism <- samp.dat$organism
  Cell.HY_EA$cell_name <- samp.dat$cell_name
  Cell.HY_EA$load_name <- samp.dat$load_name
  Cell.HY_EA$sample_id <- samp.dat$sample_id
  Cell.HY_EA$cellNames <- samp.dat$bc_gex_match
  Cell.HY_EA[["tech"]] <- c("Multiome")
  Cell.HY_EA[["percent.mt"]] <- PercentageFeatureSet(Cell.HY_EA, pattern = "^mt-")
  
  ncol(Cell.HY_EA); num_cell = num_cell + ncol(Cell.HY_EA)
  Cell.HY_EA <- subset(x = Cell.HY_EA, 
                         subset = doublet_score < 0.3 & nFeature_RNA > 1000 & nCount_RNA < 150000 & percent.mt < 10)
  ncol(Cell.HY_EA); num_cell_F = num_cell_F + ncol(Cell.HY_EA)
  
  counts <- Cell.HY_EA@assays$RNA$counts
  save(counts, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Counts.HY_EA_",i,".rda"))
  save(Cell.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell.HY_EA_",i,".rda"))
}

############################################################################################################
# WB Mapping 
# use docker image : path/to/scrattch_mapping_latest.sif
library(dplyr)
library(scrattch.hicat)
library(Matrix)
library(data.table)
library(arrow)

fpath_R <- "path/to/Source_file"   # NOTE: folder with the R helpers sourced here and in Step_4 (see README)
fpath_out_new <- "path/to/2023_HY-EA/submission_4"   # NOTE: project folder (Data/, Analysis/) used by all Step scripts
fpath_data <- file.path(fpath_out_new,"Data/behavior_snRNA-seq")
Mapping_DIR <- file.path(fpath_out_new,"Analysis/Mapping")

source(file.path(fpath_HANN,"HANN.R"))   # NOTE: was fpath_R/Mapping/; repo: third_party/scrattch.mapping/Step_1 (fpath_HANN, Step_0)
source(file.path(fpath_HANN,"HANN_build.R"))
source(file.path(fpath_HANN,"HANN_utils.R"))
source(file.path(fpath_HANN,"HANN_prepareTaxonomy.R"))

i<-7   # NOTE: run lines 80-104 for each dataset in turn, i = 1 to 7 (the file was saved at i = 7)
load(paste0(fpath_data,"/Counts.HY_EA_",i,".rda"))
save_fname <- paste0("HY_EA_",i)
prefix <- '10X_nuclei_v3'

qdat <- logCPM(counts)
rm(counts)

# hierarchical (HANN) mapping
hmapped = run_mapping_on_taxonomy(
  qdat,                       # qdat : log normalized count matrix (gene x cell)
  # Taxonomy='AIT21.0_mouse', # taxonomy
  Taxonomy="AIT21.0_root_curated", # taxonomy
  TaxHome='path/to/Taxonomies/',
  prefix=prefix,             # prefix for your data platform (SS, 10X_cells_v2, 10X_cells_v3, 10X_nuclei_v3,MFISH)
  prebuild=TRUE,             # if the taxonomy is available for your platform, use it.
  newbuild=TRUE,              #
  mapping.method='hierarchy', # 'flat','hierarchy' (AIT12.0_mouse: only flat)
  nlevel=4,
  mc.cores=25,                # lower this to 5 if the run fails due to the memory
  iter=100,
  blocksize=5000)

fname <- paste0(save_fname,"_HANN_AIT21_v21_curated_hierarchy.result.rda")
save(hmapped, file=file.path(Mapping_DIR,fname))

############################################################################################################
# Apply WB Mapping Result
# load.info <- read.csv(file.path(fpath_out_new,"Data/csv/Beh_snRNA-seq_load_info.csv"), header = TRUE)
# load.info$num_QC <- NA_real_
load.info <- read.csv(file.path(fpath_out_new,"Data/csv/Beh_snRNA-seq_load_info_new.csv"), header = TRUE)
Mapping_DIR <- file.path(fpath_out_new,"Analysis/Mapping")
load("path/to/rm.genes.rda")   # NOTE: provides rm.genes, the genes summed into qc.score below
fpath_QC <- file.path(fpath_out_new,"Analysis/QC_results")

for (i in 1:length(fname.mat)) {
  # i<-7
  load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell.HY_EA_",i,".rda"))
  load(paste0(Mapping_DIR,"/HY_EA_",i,"_HANN_AIT21_v21_curated_hierarchy.result.rda"))
  map.info = hmapped

  all.cells <- Cells(Cell.HY_EA)
  sdx = match(all.cells,map.info$best.map.df$sample_id)
  Cell.HY_EA$HANN_AIT21_best.cl <- as.integer(map.info$best.map.df$best.cl[sdx])
  Cell.HY_EA$HANN_AIT21_prob <- map.info$best.map.df$prob[sdx]
  Cell.HY_EA$HANN_AIT21_avg.cor <-map.info$best.map.df$avg.cor[sdx]
  Cell.HY_EA$HANN_AIT21_cor.zscore <-map.info$best.map.df$cor.zscore[sdx]
  
  ind_cl <- match(Cell.HY_EA$HANN_AIT21_best.cl,cl.df$cl)
  Cell.HY_EA$HANN_AIT21_class_id <- cl.df$class_id[ind_cl]
  Cell.HY_EA$HANN_AIT21_class_label <- cl.df$class_label[ind_cl]
  Cell.HY_EA$HANN_AIT21_class_id_label <- cl.df$class_id_label[ind_cl]
  Cell.HY_EA$HANN_AIT21_subclass_id <- cl.df$subclass_id[ind_cl]
  Cell.HY_EA$HANN_AIT21_subclass_label <- cl.df$subclass_label[ind_cl]
  Cell.HY_EA$HANN_AIT21_subclass_id_label <- cl.df$subclass_id_label[ind_cl]
  Cell.HY_EA$HANN_AIT21_supertype_id <- cl.df$supertype_id[ind_cl]
  Cell.HY_EA$HANN_AIT21_supertype_label <- cl.df$supertype_label[ind_cl]
  Cell.HY_EA$HANN_AIT21_supertype_id_label <- cl.df$supertype_id_label[ind_cl]
  Cell.HY_EA$HANN_AIT21_cluster_id <- cl.df$cluster_id[ind_cl]
  Cell.HY_EA$HANN_AIT21_cluster_id_label <- cl.df$cluster_id_label[ind_cl]
  
  ind <- match(Cell.HY_EA$load_name,load.info$load_name)
  Cell.HY_EA$Exp_condition <- load.info$Exp_condition[ind]
  Cell.HY_EA$Exp_condition_F <- load.info$Exp_condition_F[ind]
  Cell.HY_EA$Exp_condition_d <- load.info$Exp_condition_d[ind]
  Cell.HY_EA$exclude_lib <- load.info$exclude[ind]
  
  norm.data <- logCPM(Cell.HY_EA[["RNA"]]$counts)
  rm.genes.new <- c("Atp5mpl")
  qc.genes = union(rm.genes,rm.genes.new)
  all.genes = Features(Cell.HY_EA)
  gdx = match(intersect(all.genes, qc.genes), all.genes)
  MMM = norm.data[gdx,]
  qc.score = apply(MMM, 2, sum)
  sdx = match(colnames(norm.data), Cells(Cell.HY_EA))
  Cell.HY_EA@meta.data$qc.score <- qc.score[sdx]
  rm(norm.data,MMM)
  
  Cell.HY_EA$HANN_AIT21_class_b <- Cell.HY_EA$HANN_AIT21_class_label
  sdx <- match(Cell.HY_EA$HANN_AIT21_class_id,select.class.NN)
  ind_N <- which(is.na(sdx))
  ind_NN <- which(!is.na(sdx))
  Cell.HY_EA$HANN_AIT21_class_b[ind_N] <- "Neuron"
  Cell.HY_EA$HANN_AIT21_class_b[ind_NN] <- "NN"
  save(Cell.HY_EA, file=paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell.HY_EA_",i,".rda"))
  
  load_name <- unique(Cell.HY_EA$load_name)
  Idents(Cell.HY_EA) <- "load_name"
  num_QC <- matrix(0,nrow = length(load_name), ncol = 1)
  for (j in 1:length(load_name)) {
    # j<-1
    temp.data <- subset(Cell.HY_EA, idents = load_name[j])
    ind_N <- which(temp.data$HANN_AIT21_class_b == "Neuron")
    ind_QC <- which(temp.data$qc.score>200 & temp.data$nFeature_RNA>2000 &
                      temp.data$doublet_score<0.3 & temp.data$HANN_AIT21_avg.cor>0.5)
    ind_cell <- intersect(ind_N,ind_QC)
    num_QC[j] <- length(ind_cell)
    Idents(temp.data) <- "HANN_AIT21_class_b"
    levels(temp.data) <- sort(levels(temp.data))
    p1<-FeatureScatter(temp.data, feature1 = "nFeature_RNA", feature2 = "qc.score",pt.size = 0.1)
    temp_r <- p1$labels$title
    p1$labels$title <- paste0(load_name[j]," / QC-passed: ",num_QC[j]," / r: ",temp_r)
    pdf(file = paste0(fpath_QC,"/QC_results_",i,"/",load_name[j],".pdf"),
        width = 5, height = 5)
    plot = p1 + xlim(c(0,10000)) + ylim(c(0,600)) +
      geom_vline(xintercept =1000,col='green',lwd=1,lty='dashed') +
      geom_vline(xintercept =2000,col='purple',lwd=1,lty='dashed') +
      geom_hline(yintercept =100,col='green',lwd=1,lty='dashed') +
      geom_hline(yintercept =200,col='purple',lwd=1,lty='dashed')
    print(plot)
    dev.off()
  }
  sdx <- match(load_name, load.info$load_name)
  load.info$num_QC[sdx] <- num_QC
}
write.csv(load.info, file = file.path(fpath_out_new,"Data/csv/Beh_snRNA-seq_load_info_new.csv"))

############################################################################################################
select.st.HY_EA_1 <- select.st.HY_EA[select.st.HY_EA<482]
select.st.HY_EA_2 <- setdiff(select.st.HY_EA,select.st.HY_EA_1)

x <- load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell.HY_EA_3.rda"))
assign("Cell.Psil_Ket_1",get(x))
x <- load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell.HY_EA_4.rda"))
assign("Cell.Psil_Ket_2",get(x))
Cell.HY_EA <- merge(x=Cell.Psil_Ket_1, y=Cell.Psil_Ket_2)

# ind_i<-5
# load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell.HY_EA_",i,".rda"))

temp.data <- subset(Cell.HY_EA, subset = HANN_AIT21_avg.cor > 0.5 & nFeature_RNA > 2000)

ind_st <- as.numeric(unique(row.names(table(temp.data$HANN_AIT21_supertype_id))))
select.st <- intersect(ind_st,select.st.HY_EA)
Idents(temp.data) <- "HANN_AIT21_supertype_id"
temp.data <- subset(temp.data, idents = select.st)

# Dotplots
i<-2
GOI <- sort(intersect(IEGs.Tyssowski_1,rownames(temp.data)))
Idents(temp.data) <- "Exp_condition"
tmp.data <- subset(temp.data, idents = Behav.levels[i])
rep_name <- row.names(table(tmp.data$external_donor_name))
Idents(tmp.data) <- "external_donor_name"

print(rep_name)
j<-1
tmptmp <- subset(tmp.data, idents = rep_name[j])
ind_st <- as.numeric(unique(row.names(table(tmptmp$HANN_AIT21_supertype_id))))
# select.st <- intersect(ind_st,select.st.HY_EA_1)
select.st <- intersect(ind_st,select.st.HY_EA_2)
Idents(tmptmp) <- "HANN_AIT21_supertype_id"
tmptmp <- subset(tmptmp, idents = select.st)

new.levels <- sort(unique(tmptmp$HANN_AIT21_supertype_id))
tmptmp@meta.data$HANN_AIT21_supertype_id <- factor(tmptmp@meta.data$HANN_AIT21_supertype_id, levels = new.levels)
Idents(tmptmp) <- "HANN_AIT21_supertype_id"
# DotPlot(tmptmp, features = GOI) + RotatedAxis() + coord_flip()
DotPlot(tmptmp, features = GOI) + RotatedAxis() + coord_flip() + NoLegend()
sprintf(paste0(Behav.levels[i],"_",rep_name[j]," n=",ncol(tmptmp)))

############################################################################################################
load.info <- read.csv(file.path(fpath_out_new,"Data/csv/Beh_snRNA-seq_load_info_new.csv"), header = TRUE)

# Case #1: HY-PAL (anterior)   [NOTE: run lines 242-302 once per case: with line 245 (Case #1), then with line 248 (Case #2)]
ind_lib <- c(1,3,5,6); fname_pre <- "ant"; ROI <- roi.levels[1:2]

# Case #2: HY-STR (posterior)
ind_lib <- c(2,4,5,6,7); fname_pre <- "pos"; ROI <- roi.levels[3:4]

results <- list()
for (j in 1:length(ind_lib)) {
  i<-ind_lib[j]
  load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell.HY_EA_",i,".rda"))
  # table(Cell.HY_EA$roi)
  
  ind <- match(Cell.HY_EA$load_name,load.info$load_name)
  Cell.HY_EA$Exp_condition <- load.info$Exp_condition[ind]
  Cell.HY_EA$Exp_condition_F <- load.info$Exp_condition_F[ind]
  Cell.HY_EA$Exp_condition_d <- load.info$Exp_condition_d[ind]
  Cell.HY_EA$exclude_lib <- load.info$exclude[ind]
  
  Idents(Cell.HY_EA) <- "exclude_lib"
  print(ncol(Cell.HY_EA))
  Cell.HY_EA <- subset(Cell.HY_EA, idents = "No")
  print(ncol(Cell.HY_EA))
  Idents(Cell.HY_EA) <- "roi"
  Cell.HY_EA <- subset(Cell.HY_EA, idents = intersect(levels(Cell.HY_EA),ROI))
  
  results[[paste0("Cell.HY_EA_", j)]] <- Cell.HY_EA
}

Cell_F.HY_EA <- merge(
  x = results[[1]],
  y = results[-1],
  # add.cell.ids = names(results),   # prefixes barcodes so they stay unique
  project = paste0("HY_EA_",fname_pre)
)
# Cell_F.HY_EA <- JoinLayers(Cell_F.HY_EA)
# Layers(Cell_F.HY_EA)              # should now show just "counts" (plus "data" if normalized)
table(Cell_F.HY_EA$roi)
table(Cell_F.HY_EA$load_name)
table(Cell_F.HY_EA$external_donor_name)
rm(results)

table(Cell_F.HY_EA$roi)
Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = "roi")
current.cluster.ids <- c("Mouse Multiome HY-PAL - MEZ-PVZ-PVR-BST ant",
                         "Mouse Multiome HY-PAL - MEZ-PVZ-PVR-BST post",
                         "Mouse Multiome HY-STR - MEZ-PVZ-PVR-CEA-MEA ant",
                         "Mouse Multiome HY-STR - MEZ-PVZ-PVR-CEA-MEA post")
new.cluster.ids <- c("ROI-1","ROI-2","ROI-3","ROI-4")
Cell_F.HY_EA@active.ident <- plyr::mapvalues(x = Cell_F.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
Cell_F.HY_EA[["roi_d"]] <- Idents(object = Cell_F.HY_EA)
table(Cell_F.HY_EA$roi_d)

Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = "roi")
new.cluster.ids <- c("Anterior","Anterior","Posterior","Posterior")
Cell_F.HY_EA@active.ident <- plyr::mapvalues(x = Cell_F.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
Cell_F.HY_EA[["roi_AP"]] <- Idents(object = Cell_F.HY_EA)
table(Cell_F.HY_EA$roi_AP)

save(Cell_F.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell_F.HY_EA_",fname_pre,".rda"))
