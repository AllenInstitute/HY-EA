# Behavior_snRNAseq_step_1_pre_QC.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# This July version prepared four 10x Multiome datasets. The final revision adds three datasets
# dated September 2026: R/final_revision/1_data_prep/Step_1_HY_EA_Beh_snRNA-seq_QC_1st_v2.R.
# Behavior + snRNA-seq pipeline, step 1: pre-QC preparation of the Seurat object.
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
library(scrattch.hicat)
library(data.table)
library(dittoSeq)

genes.IEGs <- c(IEGs.Tyssowski_1,IEGs.Tyssowski_2)

BOI <- c("Control_M","Attack_M","Sexual_M","Control_F","Sexual_F","Control_Fear","Fear_strong",
         "Control_Feeding","Fasting","Re-fed_0.5","Control_Mother","Maternal_Aggression")

load.info <- read.csv("path/to/HY_EA_load_info.csv")

#1 - Multiome (1)
load("path/to/ARC_LIMS_HEAD_Network_PAL_RNAonly_mat_240105.rda")
load("path/to/ARC_LIMS_HEAD_Network_PAL_MTX-12023_RNAonly_samp.dat_240105.rda")
Cell.HY_EA_1 <- CreateSeuratObject(mat, project = "HY_EA_Multiome")
Cell.HY_EA_1@meta.data$exclude2 <- samp.dat$exclude2
Cell.HY_EA_1@meta.data$doublet_score <- samp.dat$doublet_score
Cell.HY_EA_1@meta.data$roi <- samp.dat$roi
Cell.HY_EA_1@meta.data$method <- samp.dat$method
Cell.HY_EA_1@meta.data$cell_prep_type <- samp.dat$cell_prep_type
Cell.HY_EA_1@meta.data$sex <- samp.dat$sex
Cell.HY_EA_1@meta.data$age <- samp.dat$age
Cell.HY_EA_1@meta.data$external_donor_name <- samp.dat$external_donor_name
Cell.HY_EA_1@meta.data$organism <- samp.dat$organism
Cell.HY_EA_1@meta.data$cell_name <- samp.dat$cell_name
Cell.HY_EA_1@meta.data$load_name <- samp.dat$load_name
Cell.HY_EA_1@meta.data$sample_id <- samp.dat$sample_id
Cell.HY_EA_1@meta.data$cellNames <- samp.dat$bc_gex_match
Cell.HY_EA_1[["tech"]] <- c("Multiome")

#2 - Multiome (2)
load("path/to/ARC_LIMS_HEAD_Network_STR_RNAonly_mat_240108.rda")
load("path/to/ARC_LIMS_HEAD_Network_STR_RNAonly_samp.dat_240108.rda")
Cell.HY_EA_2 <- CreateSeuratObject(mat, project = "HY_EA_Multiome_PAL")
Cell.HY_EA_2@meta.data$exclude2 <- samp.dat$exclude2
Cell.HY_EA_2@meta.data$doublet_score <- samp.dat$doublet_score
Cell.HY_EA_2@meta.data$roi <- samp.dat$roi
Cell.HY_EA_2@meta.data$method <- samp.dat$method
Cell.HY_EA_2@meta.data$cell_prep_type <- samp.dat$cell_prep_type
Cell.HY_EA_2@meta.data$sex <- samp.dat$sex
Cell.HY_EA_2@meta.data$age <- samp.dat$age
Cell.HY_EA_2@meta.data$external_donor_name <- samp.dat$external_donor_name
Cell.HY_EA_2@meta.data$organism <- samp.dat$organism
Cell.HY_EA_2@meta.data$cell_name <- samp.dat$cell_name
Cell.HY_EA_2@meta.data$load_name <- samp.dat$load_name
Cell.HY_EA_2@meta.data$sample_id <- samp.dat$sample_id
Cell.HY_EA_2@meta.data$cellNames <- samp.dat$bc_gex_match
Cell.HY_EA_2[["tech"]] <- c("Multiome")

#3 - Multiome (3)
load("path/to/ARC_LIMS_RTX_HEADsup_PAL_RNAonly_mat_231012.rda")
load("path/to/ARC_LIMS_RTX_HEADsup_PAL_RNAonly_samp.dat_231012.rda")
Cell.HY_EA_3 <- CreateSeuratObject(mat, project = "HY_EA_Multiome_PAL")
Cell.HY_EA_3@meta.data$exclude2 <- samp.dat$exclude2
Cell.HY_EA_3@meta.data$doublet_score <- samp.dat$doublet_score
Cell.HY_EA_3@meta.data$roi <- samp.dat$roi
Cell.HY_EA_3@meta.data$method <- samp.dat$method
Cell.HY_EA_3@meta.data$cell_prep_type <- samp.dat$cell_prep_type
Cell.HY_EA_3@meta.data$sex <- samp.dat$sex
Cell.HY_EA_3@meta.data$age <- samp.dat$age
Cell.HY_EA_3@meta.data$external_donor_name <- samp.dat$external_donor_name
Cell.HY_EA_3@meta.data$organism <- samp.dat$organism
Cell.HY_EA_3@meta.data$cell_name <- samp.dat$cell_name
Cell.HY_EA_3@meta.data$load_name <- samp.dat$load_name
Cell.HY_EA_3@meta.data$sample_id <- samp.dat$sample_id
Cell.HY_EA_3@meta.data$cellNames <- samp.dat$bc_gex_match
Cell.HY_EA_3[["tech"]] <- c("Multiome")

#4 - Multiome (4)
load("path/to/ARC_LIMS_RTX_HEADsup_STR_RNAonly_mat_231012.rda")
load("path/to/ARC_LIMS_RTX_HEADsup_STR_RNAonly_samp.dat_231012.rda")
Cell.HY_EA_4 <- CreateSeuratObject(mat, project = "HEAD_Multiome_STR")
Cell.HY_EA_4@meta.data$exclude2 <- samp.dat$exclude2
Cell.HY_EA_4@meta.data$doublet_score <- samp.dat$doublet_score
Cell.HY_EA_4@meta.data$roi <- samp.dat$roi
Cell.HY_EA_4@meta.data$method <- samp.dat$method
Cell.HY_EA_4@meta.data$cell_prep_type <- samp.dat$cell_prep_type
Cell.HY_EA_4@meta.data$sex <- samp.dat$sex
Cell.HY_EA_4@meta.data$age <- samp.dat$age
Cell.HY_EA_4@meta.data$external_donor_name <- samp.dat$external_donor_name
Cell.HY_EA_4@meta.data$organism <- samp.dat$organism
Cell.HY_EA_4@meta.data$cell_name <- samp.dat$cell_name
Cell.HY_EA_4@meta.data$load_name <- samp.dat$load_name
Cell.HY_EA_4@meta.data$sample_id <- samp.dat$sample_id
Cell.HY_EA_4@meta.data$cellNames <- samp.dat$bc_gex_match
Cell.HY_EA_4[["tech"]] <- c("Multiome")

Cell.HY_EA_1[["percent.mt"]] <- PercentageFeatureSet(Cell.HY_EA_1, pattern = "^mt-")
Cell.HY_EA_2[["percent.mt"]] <- PercentageFeatureSet(Cell.HY_EA_2, pattern = "^mt-")
Cell.HY_EA_3[["percent.mt"]] <- PercentageFeatureSet(Cell.HY_EA_3, pattern = "^mt-")
Cell.HY_EA_4[["percent.mt"]] <- PercentageFeatureSet(Cell.HY_EA_4, pattern = "^mt-")

Cell.HY_EA_1 <- subset(x = Cell.HY_EA_1, 
                       subset = doublet_score < 0.3 & nFeature_RNA > 1000 & nCount_RNA < 150000 & percent.mt < 10)
Cell.HY_EA_2 <- subset(x = Cell.HY_EA_2, 
                       subset = doublet_score < 0.3 & nFeature_RNA > 1000 & nCount_RNA < 150000 & percent.mt < 10)
Cell.HY_EA_3 <- subset(x = Cell.HY_EA_3, 
                       subset = doublet_score < 0.3 & nFeature_RNA > 1000 & nCount_RNA < 150000 & percent.mt < 10)
Cell.HY_EA_4 <- subset(x = Cell.HY_EA_4, 
                       subset = doublet_score < 0.3 & nFeature_RNA > 1000 & nCount_RNA < 150000 & percent.mt < 10)

# for MapMyCell 
counts <- Cell.HY_EA_1@assays$RNA@counts
save(counts, file = "path/to/Counts.Cell.HY_EA_1_2024_01_10.rda")
counts <- Cell.HY_EA_2@assays$RNA@counts
save(counts, file = "path/to/Counts.Cell.HY_EA_2_2024_01_10.rda")
counts <- Cell.HY_EA_3@assays$RNA@counts
save(counts, file = "path/to/Counts.Cell.HY_EA_3_2024_01_10.rda")
counts <- Cell.HY_EA_4@assays$RNA@counts
save(counts, file = "path/to/Counts.Cell.HY_EA_4_2024_01_10.rda")

############################################################################################################
# Apply MapMyCell Result
load("path/to/HY_EA_1_2024_01_10_WB_v21_curated_hierarchy.result.rda")
map.info = hmapped

all.cells <- colnames(Cell.HY_EA_1@assays$RNA@counts)
sdx = match(all.cells,map.info$best.map.df$sample_id)
Cell.HY_EA_1@meta.data$WB_best.cl <- as.integer(map.info$best.map.df$best.cl[sdx])
Cell.HY_EA_1@meta.data$WB_prob <- map.info$best.map.df$prob[sdx]
Cell.HY_EA_1@meta.data$WB_avg.cor <-map.info$best.map.df$avg.cor[sdx]
Cell.HY_EA_1@meta.data$WB_cor.zscore <-map.info$best.map.df$cor.zscore[sdx]

ind_cl <- match(Cell.HY_EA_1@meta.data$WB_best.cl,cl.df.clean$cl)
Cell.HY_EA_1@meta.data$WB_class_id <- cl.df.clean$class_id[ind_cl]
Cell.HY_EA_1@meta.data$WB_class_label <- cl.df.clean$class_label[ind_cl]
Cell.HY_EA_1@meta.data$WB_class_id_label <- cl.df.clean$class_id_label[ind_cl]
Cell.HY_EA_1@meta.data$WB_subclass_id <- cl.df.clean$subclass_id[ind_cl]
Cell.HY_EA_1@meta.data$WB_subclass_label <- cl.df.clean$subclass_label[ind_cl]
Cell.HY_EA_1@meta.data$WB_subclass_id_label <- cl.df.clean$subclass_id_label[ind_cl]
Cell.HY_EA_1@meta.data$WB_supertype_id <- cl.df.clean$supertype_id[ind_cl]
Cell.HY_EA_1@meta.data$WB_supertype_label <- cl.df.clean$supertype_label[ind_cl]
Cell.HY_EA_1@meta.data$WB_supertype_id_label <- cl.df.clean$supertype_id_label[ind_cl]
Cell.HY_EA_1@meta.data$WB_cluster_id <- cl.df.clean$cluster_id[ind_cl]
Cell.HY_EA_1@meta.data$WB_cluster_id_label <- cl.df.clean$cluster_id_label[ind_cl]

load("path/to/HY_EA_2_2024_01_10_WB_v21_curated_hierarchy.result.rda")
map.info = hmapped

all.cells <- colnames(Cell.HY_EA_2@assays$RNA@counts)
sdx = match(all.cells,map.info$best.map.df$sample_id)
Cell.HY_EA_2@meta.data$WB_best.cl <- as.integer(map.info$best.map.df$best.cl[sdx])
Cell.HY_EA_2@meta.data$WB_prob <- map.info$best.map.df$prob[sdx]
Cell.HY_EA_2@meta.data$WB_avg.cor <-map.info$best.map.df$avg.cor[sdx]
Cell.HY_EA_2@meta.data$WB_cor.zscore <-map.info$best.map.df$cor.zscore[sdx]

ind_cl <- match(Cell.HY_EA_2@meta.data$WB_best.cl,cl.df.clean$cl)
Cell.HY_EA_2@meta.data$WB_class_id <- cl.df.clean$class_id[ind_cl]
Cell.HY_EA_2@meta.data$WB_class_label <- cl.df.clean$class_label[ind_cl]
Cell.HY_EA_2@meta.data$WB_class_id_label <- cl.df.clean$class_id_label[ind_cl]
Cell.HY_EA_2@meta.data$WB_subclass_id <- cl.df.clean$subclass_id[ind_cl]
Cell.HY_EA_2@meta.data$WB_subclass_label <- cl.df.clean$subclass_label[ind_cl]
Cell.HY_EA_2@meta.data$WB_subclass_id_label <- cl.df.clean$subclass_id_label[ind_cl]
Cell.HY_EA_2@meta.data$WB_supertype_id <- cl.df.clean$supertype_id[ind_cl]
Cell.HY_EA_2@meta.data$WB_supertype_label <- cl.df.clean$supertype_label[ind_cl]
Cell.HY_EA_2@meta.data$WB_supertype_id_label <- cl.df.clean$supertype_id_label[ind_cl]
Cell.HY_EA_2@meta.data$WB_cluster_id <- cl.df.clean$cluster_id[ind_cl]
Cell.HY_EA_2@meta.data$WB_cluster_id_label <- cl.df.clean$cluster_id_label[ind_cl]

load("path/to/HY_EA_3_2024_01_10_WB_v21_curated_hierarchy.result.rda")
map.info = hmapped

all.cells <- colnames(Cell.HY_EA_3@assays$RNA@counts)
sdx = match(all.cells,map.info$best.map.df$sample_id)
Cell.HY_EA_3@meta.data$WB_best.cl <- as.integer(map.info$best.map.df$best.cl[sdx])
Cell.HY_EA_3@meta.data$WB_prob <- map.info$best.map.df$prob[sdx]
Cell.HY_EA_3@meta.data$WB_avg.cor <-map.info$best.map.df$avg.cor[sdx]
Cell.HY_EA_3@meta.data$WB_cor.zscore <-map.info$best.map.df$cor.zscore[sdx]

ind_cl <- match(Cell.HY_EA_3@meta.data$WB_best.cl,cl.df.clean$cl)
Cell.HY_EA_3@meta.data$WB_class_id <- cl.df.clean$class_id[ind_cl]
Cell.HY_EA_3@meta.data$WB_class_label <- cl.df.clean$class_label[ind_cl]
Cell.HY_EA_3@meta.data$WB_class_id_label <- cl.df.clean$class_id_label[ind_cl]
Cell.HY_EA_3@meta.data$WB_subclass_id <- cl.df.clean$subclass_id[ind_cl]
Cell.HY_EA_3@meta.data$WB_subclass_label <- cl.df.clean$subclass_label[ind_cl]
Cell.HY_EA_3@meta.data$WB_subclass_id_label <- cl.df.clean$subclass_id_label[ind_cl]
Cell.HY_EA_3@meta.data$WB_supertype_id <- cl.df.clean$supertype_id[ind_cl]
Cell.HY_EA_3@meta.data$WB_supertype_label <- cl.df.clean$supertype_label[ind_cl]
Cell.HY_EA_3@meta.data$WB_supertype_id_label <- cl.df.clean$supertype_id_label[ind_cl]
Cell.HY_EA_3@meta.data$WB_cluster_id <- cl.df.clean$cluster_id[ind_cl]
Cell.HY_EA_3@meta.data$WB_cluster_id_label <- cl.df.clean$cluster_id_label[ind_cl]

load("path/to/HY_EA_4_2024_01_10_WB_v21_curated_hierarchy.result.rda")
map.info = hmapped

all.cells <- colnames(Cell.HY_EA_4@assays$RNA@counts)
sdx = match(all.cells,map.info$best.map.df$sample_id)
Cell.HY_EA_4@meta.data$WB_best.cl <- as.integer(map.info$best.map.df$best.cl[sdx])
Cell.HY_EA_4@meta.data$WB_prob <- map.info$best.map.df$prob[sdx]
Cell.HY_EA_4@meta.data$WB_avg.cor <-map.info$best.map.df$avg.cor[sdx]
Cell.HY_EA_4@meta.data$WB_cor.zscore <-map.info$best.map.df$cor.zscore[sdx]

ind_cl <- match(Cell.HY_EA_4@meta.data$WB_best.cl,cl.df.clean$cl)
Cell.HY_EA_4@meta.data$WB_class_id <- cl.df.clean$class_id[ind_cl]
Cell.HY_EA_4@meta.data$WB_class_label <- cl.df.clean$class_label[ind_cl]
Cell.HY_EA_4@meta.data$WB_class_id_label <- cl.df.clean$class_id_label[ind_cl]
Cell.HY_EA_4@meta.data$WB_subclass_id <- cl.df.clean$subclass_id[ind_cl]
Cell.HY_EA_4@meta.data$WB_subclass_label <- cl.df.clean$subclass_label[ind_cl]
Cell.HY_EA_4@meta.data$WB_subclass_id_label <- cl.df.clean$subclass_id_label[ind_cl]
Cell.HY_EA_4@meta.data$WB_supertype_id <- cl.df.clean$supertype_id[ind_cl]
Cell.HY_EA_4@meta.data$WB_supertype_label <- cl.df.clean$supertype_label[ind_cl]
Cell.HY_EA_4@meta.data$WB_supertype_id_label <- cl.df.clean$supertype_id_label[ind_cl]
Cell.HY_EA_4@meta.data$WB_cluster_id <- cl.df.clean$cluster_id[ind_cl]
Cell.HY_EA_4@meta.data$WB_cluster_id_label <- cl.df.clean$cluster_id_label[ind_cl]

############################################################################################################
ind <- match(Cell.HY_EA_1$load_name,load.info$load_name)
Cell.HY_EA_1@meta.data$Exp_condition <- load.info$Exp_condition[ind]
Cell.HY_EA_1@meta.data$Exp_condition_F <- load.info$Exp_condition_F[ind]
Cell.HY_EA_1@meta.data$exclude <- load.info$exclude[ind]
ind <- match(Cell.HY_EA_2$load_name,load.info$load_name)
Cell.HY_EA_2@meta.data$Exp_condition <- load.info$Exp_condition[ind]
Cell.HY_EA_2@meta.data$Exp_condition_F <- load.info$Exp_condition_F[ind]
Cell.HY_EA_2@meta.data$exclude <- load.info$exclude[ind]
ind <- match(Cell.HY_EA_3$load_name,load.info$load_name)
Cell.HY_EA_3@meta.data$Exp_condition <- load.info$Exp_condition[ind]
Cell.HY_EA_3@meta.data$Exp_condition_F <- load.info$Exp_condition_F[ind]
Cell.HY_EA_3@meta.data$exclude <- load.info$exclude[ind]
ind <- match(Cell.HY_EA_4$load_name,load.info$load_name)
Cell.HY_EA_4@meta.data$Exp_condition <- load.info$Exp_condition[ind]
Cell.HY_EA_4@meta.data$Exp_condition_F <- load.info$Exp_condition_F[ind]
Cell.HY_EA_4@meta.data$exclude <- load.info$exclude[ind]

Idents(Cell.HY_EA_1) <- "exclude"
Cell.HY_EA_1 <- subset(Cell.HY_EA_1, idents = "No")
Idents(Cell.HY_EA_2) <- "exclude"
Cell.HY_EA_2 <- subset(Cell.HY_EA_2, idents = "No")
Idents(Cell.HY_EA_3) <- "exclude"
Cell.HY_EA_3 <- subset(Cell.HY_EA_3, idents = "No")
Idents(Cell.HY_EA_4) <- "exclude"
Cell.HY_EA_4 <- subset(Cell.HY_EA_4, idents = "No")

Cell_F.HY_EA <- merge(Cell.HY_EA_1,Cell.HY_EA_2)
save(Cell_F.HY_EA, file = "path/to/Cell_F.HY_EA_1_2024_02_15.rda")
Cell_F.HY_EA <- merge(Cell.HY_EA_3,Cell.HY_EA_4)
save(Cell_F.HY_EA, file = "path/to/Cell_F.HY_EA_2_2024_02_15.rda")
