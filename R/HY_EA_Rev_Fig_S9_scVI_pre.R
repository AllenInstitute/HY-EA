# HY_EA_Rev_Fig_S9_scVI_pre.R
# Writes per-dataset inputs for scVI integration (no figure panel). The 6,000-gene input of the final scVI model is built in R/final_revision/1_data_prep/.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(devtools)
library(Seurat)
library(ggplot2)
library(tidyverse)
library(pracma)
library(scrattch.hicat)
library(data.table)
options(stringsAsFactors = FALSE)

library(reticulate)
library(Matrix)
library(anndata)
use_condaenv("<your-conda-env>")   # NOTE: set your own reticulate conda env

# scRNA-seq (ref)
WMB = read_h5ad("path/to/AIT21.all.freeze.230815.h5ad", backed='r')
HY_EA <- WMB[WMB$obs$cluster_id %in% select.cl.HY_EA, ]
rm(WMB)
write_h5ad(HY_EA,"path/to/scRNAseq_HY_EA.h5ad")

adata <- anndata::read_h5ad("path/to/scRNAseq_HY_EA.h5ad")
mat <- adata$X
mat <- Matrix::t(mat)
mat <- as(mat, "CsparseMatrix")
# rownames(mat) <- adata$var$gene_name
# samp.dat <- adata$obs
rm(adata)

###################################################################################
# Multiome (behavior)
load("path/to/Neuron_F.HY_EA_AIT21.rda")

MOI = c('load_name','roi_d','sex','tech','Exp_condition_F','nCount_RNA','nFeature_RNA','percent.mt',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')
ad <- AnnData(
  X = Matrix::t(Neuron_F.HY_EA@assays$RNA@counts),
  obs = Neuron_F.HY_EA@meta.data[,MOI])
# ad$var_names
# ad$obs_names
write_h5ad(ad,"path/to/Multiome_behavior_HY_EA.h5ad")
rm(ad)

#####################################################################################
# HypoMap
hypoMap_pre <- readRDS("RData/HypoMap.rds")
Idents(hypoMap_pre) <- "WB_class_id"
hypoMap <- subset(hypoMap_pre, idents = select.class.HY_EA)
Idents(hypoMap) <- "Dataset"
Dataset_all <- row.names(table(hypoMap$Dataset))
data_ex <- c("Affinati10x","Kim10x","Anderson10x")
hypoMap <- subset(hypoMap, idents = setdiff(Dataset_all,data_ex))
hypoMap$sex <- hypoMap$Sex
hypoMap$tech <- hypoMap$Technology

ind = which(hypoMap$Dataset == "Rupp10x")
hypoMap$tech[ind] = "10xv3_nuc"
ind = which(hypoMap$Dataset == "Dowsett10xnuc")
hypoMap$tech[ind] = "10xv3_nuc"

MOI = c('Dataset_curated','sex','tech','nCount_RNA','nFeature_RNA','percent.mt',
        'Author_Region','Region_predicted','Region_summarized',
        'Author_Class_Curated','Author_CellType','C2','C7','C25','C66','C185','C286','C465',
        'C2_named','C7_named','C25_named','C66_named','C185_named','C286_named','C465_named',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')
ad <- AnnData(
  X = Matrix::t(hypoMap@assays$RNA@counts),
  obs = hypoMap@meta.data[,MOI])
# ad$var_names
# ad$obs_names
write_h5ad(ad,"path/to/HypoMap_HY_EA.h5ad")

#####################################################################################
# Kim_2019 (Male VMH)
fname <- "Kim_VMH_2019"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
Idents(temp.data) <- "tech"
temp.data <- subset(temp.data, idents = "10X_v2")
temp.data$sex <- temp.data$Sex
temp.data$tech <- c("10xv2")
MOI = c('Behav_condition','sex','tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Liu_2021 (Female VMH)
fname <- "Liu_VMH_2021"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$sex <- temp.data$Sex
temp.data$tech <- c("10xv3")
MOI = c('Behav_condition','sex','tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Affinati10x_2021 (GSE172204)
fname <- "Affinati10x_2021"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
Idents(temp.data) <- "Cell_type"
temp.data <- subset(temp.data, idents = "Neuron")
temp.data$tech <- c("10xv3_nuc")
MOI = c('tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Welch_2019 (Male/Female BNST)
fname <- "Welch_BNST_2019"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("10xv3_nuc")
MOI = c('sex','tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Knoedler_2022 (1) - BNST
fname <- "Knoedler_BNST_2022"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("10xv3_nuc")
MOI = c('tech','Condition','roi','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Knoedler_2022 (2) - MeA
fname <- "Knoedler_MeA_2022"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("10xv3_nuc")
MOI = c('tech','Condition','roi','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Knoedler_2022 (3) - POA
fname <- "Knoedler_POA_2022"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("10xv3_nuc")
MOI = c('tech','Condition','roi','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Knoedler_2022 (4) - VMH
fname <- "Knoedler_VMH_2022"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("10xv3_nuc")
MOI = c('tech','Condition','roi','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Chen_2019 (MeA)
fname <- "Chen_MeA_2019"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("Dropseq")
MOI = c('sex','tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType','clusters_GABAergic',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Xu_2020 (PVN)
fname <- "Xu_PVN_2020"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("SSv2")
MOI = c('tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# O'Leary_2022 (CEA)
fname <- "OLeary_CEA_2022"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("Customized")
MOI = c('tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Hrvatin_2020 (Preoptic)
fname <- "Hrvatin_Preoptic_2020"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
temp.data$tech <- c("10xv2_nuc")
MOI = c('tech','nCount_RNA','nFeature_RNA','percent.mt','Author_CellType','Transduced','TRAPed',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

# Osterhout_2022 (VMPO)
fname <- "Osterhout_VMPO_2022"
temp.data <- readRDS(paste0("RData/",fname,".rds"))
MOI = c('nCount_RNA','nFeature_RNA','percent.mt',
        'WB_best.cl','WB_prob','WB_avg.cor','WB_cor.zscore',
        'WB_class_id_label','WB_subclass_id_label','WB_supertype_id_label','WB_cluster_id_label',
        'WB_class_id','WB_subclass_id','WB_supertype_id','WB_cluster_id')

#####################################################################################
Idents(temp.data) <- "WB_class_id"
class.all <- row.names(table(temp.data$WB_class_id))
class.all.neuron <- setdiff(class.all,c(30:34))
temp.data.in <- subset(temp.data, idents = intersect(class.all.neuron,select.class.HY_EA))

ad <- AnnData(
  X = Matrix::t(temp.data.in@assays$RNA@counts),
  obs = temp.data.in@meta.data[,MOI])
write_h5ad(ad,paste0("path/to/",fname,"_HY_EA.h5ad"))

