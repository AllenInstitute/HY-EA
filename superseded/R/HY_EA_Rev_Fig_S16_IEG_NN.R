# HY_EA_Rev_Fig_S16_IEG_NN.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# It wrote the July activity scores of non-neuronal cells (AC_PCA_1st, AC_PCA_SCT), which only
# the superseded HY_EA_Rev_ED_Fig_16.m read. The final non-neuronal analysis
# (Matlab/final_revision/run_AS_activity_NN.m) reads activity_scores_<IEG set>.csv files instead.
# Extended Data Fig. 16: non-neuronal IEG activity-score analysis.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

# .libPaths(...)   # NOTE: set your R library path(s) here if needed

library(devtools)
library(Seurat)
library(sctransform)
library(dplyr)
library(ggplot2)
library(pracma)
library(scrattch.hicat)
library(data.table)

library(tidyverse)
library(tidymodels)
library(patchwork)
library(mixOmics)
library(plsmod)
library(vioplot)

library(ggpubr)
library(AUCell)
library(GSEABase)
library(UCell)
options(stringsAsFactors = FALSE)

select.class.NN <- as.numeric(c(30:34)) 
cl.df.NN <- cl.df.clean %>% filter(class_id %in% select.class.NN)
select.sc.NN <- unique(cl.df.NN$subclass_id)
select.st.NN <- unique(cl.df.NN$supertype_id)

IEGs_list <- list("rPRG_T" = IEGs.Tyssowski_1, "rPRG_H" = IEGs.Hrvatin_1, "IEG_Kim" = IEGs.Kim,
                  "rPRG_T_dPRG_T" = union(IEGs.Tyssowski_1,IEGs.Tyssowski_2),
                  "rPRG_T_rPRG_H" = union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),
                  "rPRG_T_rPRG_H_dPRG_T" = union(union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),IEGs.Tyssowski_2),
                  "rPRG_T_rPRG_H_IEG_Kim" = union(union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),IEGs.Kim),
                  "rPRG_T_rPRG_H_dPRG_T_IEG_Kim" = union(union(union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),IEGs.Tyssowski_2),IEGs.Kim))
fname_IEGs <- c("rPRG_T","rPRG_H","IEG_Kim",
                "rPRG_T_dPRG_T","rPRG_T_rPRG_H","rPRG_T_rPRG_H_dPRG_T",
                "rPRG_T_rPRG_H_IEG_Kim","rPRG_T_rPRG_H_dPRG_T_IEG_Kim")

Behav.levels <- c("Control_M","Attack_M","Sexual_M","Control_F","Sexual_F","Control_Fear","Fear_strong",
                  "Control_Feeding","Fasting","Re-fed_0.5","Control_Mother","Maternal_Aggression")

fname.roi <- c("ROI_1","ROI_2","ROI_3","ROI_4")
roi.levels <- c("ROI-1","ROI-2","ROI-3","ROI-4")

load("NN_F.HY_EA_AIT21.rda")
sc.df.NN <- read.csv("sc.df.act.NN_HANN.csv", header = TRUE)
st.df.NN <- read.csv("st.df.act.NN_HANN.csv", header = TRUE)
sc.df.NN$X <- NULL
st.df.NN$X <- NULL

################################################################################################################
# Calculate activity score (SCT v2) 
tmp_res <- "HANN_AIT21_supertype_id_label"
tmp_path <- "supertype_HANN_SCT_v2_NN"
fpath <- file.path(fpath_anal,paste0("path/to/",tmp_path,"/All/"))
temp.clusters <- st.df.NN$supertype_id_label

major_IEGs <- base::intersect(IEGs.Tyssowski_1,base::intersect(IEGs.Hrvatin_1,IEGs.Kim))
NN_F.HY_EA <- SetIdent(NN_F.HY_EA, value = tmp_res)
all.genes <- rownames(NN_F.HY_EA)
genes.ref <- base::intersect(all.genes,IEGs_list[[7]])
sdx_GOI.ref <- match(genes.ref,all.genes)
temp.fname <- stringr::str_replace(temp.clusters, "/", "-")

PCA_info <- matrix(0,nrow = length(temp.clusters), ncol = 6)
rownames(PCA_info) <- temp.clusters
colnames(PCA_info) <- c("ind_PC_1","PCA_var_exp_1","cor_PCA_1",
                        "ind_PC_SCT","PCA_var_exp_SCT","cor_PCA_SCT")

feature.loadings.SCT <- matrix(0,nrow = length(temp.clusters), ncol = length(genes.ref))
rownames(feature.loadings.SCT) <- temp.clusters
colnames(feature.loadings.SCT) <- genes.ref

num.GOI <- matrix(0,nrow = length(temp.clusters), ncol = 1)
rownames(num.GOI) <- temp.clusters
for (k in 1:length(temp.clusters)) {
  temp.data.k <- subset(NN_F.HY_EA, idents = temp.clusters[k])
  genes.use <- genes.ref[rowSums(as.matrix(temp.data.k@assays$RNA@counts[sdx_GOI.ref,])) > 0]
    
  DefaultAssay(temp.data.k) <- "RNA"
  temp.data.k <- NormalizeData(temp.data.k, verbose = FALSE)
  temp.data.k <- ScaleData(temp.data.k, features = genes.use, vars.to.regress = c("nCount_RNA","percent.mt"), verbose = FALSE)
  temp.data.k <- RunPCA(temp.data.k, features = genes.use, npcs = 15, verbose = FALSE)
  temp.data.k <- JackStraw(temp.data.k, num.replicate = 100, prop.freq = 0.1, verbose = FALSE)
  JS.p.values <- temp.data.k@reductions$pca@jackstraw$empirical.p.values
  
  cell.embeddings <- temp.data.k@reductions$pca@cell.embeddings
  num_dim <- dim(cell.embeddings)[2]
  var_exp <- temp.data.k@reductions$pca@stdev^2/temp.data.k@reductions$pca@misc$total.variance*100
  
  genes.var <- rownames(temp.data.k@assays$RNA@scale.data)
  sdx_GOI <- match(major_IEGs,genes.var)
  ind_GOI <- sdx_GOI[!is.na(sdx_GOI)]
  if (length(ind_GOI)>1) {
    tmp_mat <- colSums(as.matrix(temp.data.k@assays$RNA@scale.data[ind_GOI,]))  
  } else if ((length(ind_GOI) == 1)) {
    tmp_mat <- as.matrix(temp.data.k@assays$RNA@scale.data[ind_GOI,])
  }
  
  tmp_cor_PCA <- matrix(0,nrow=1,ncol=num_dim)
  for (i in 1:num_dim) {
    tmp_cor_PCA[i] = cor(cell.embeddings[,i],tmp_mat)
  }
  ind_PC.1st = which.max(abs(tmp_cor_PCA))
  
  var_exp.1st = var_exp[ind_PC.1st]
  cor_PCA.1st = tmp_cor_PCA[ind_PC.1st]
  temp.data.k$AC_PCA_1st <- sign(cor_PCA.1st)*cell.embeddings[,ind_PC.1st]
  
  IEGs_list.k <- sort(names(which(JS.p.values[,ind_PC.1st] < 0.01)))
  num.GOI[k,1] <- length(IEGs_list.k)
  
  temp.data.k <- SCTransform(temp.data.k, residual.features = IEGs_list.k, vars.to.regress = c("nCount_RNA","percent.mt"), verbose = FALSE)
  genes.SCT <- rownames(temp.data.k@assays$SCT$scale.data)
  sdx_GOI <- match(major_IEGs,genes.SCT)
  ind_GOI <- sdx_GOI[!is.na(sdx_GOI)]
  if (length(ind_GOI)>1) {
    tmp_mat <- colSums(as.matrix(temp.data.k@assays$SCT$scale.data[ind_GOI,]))  
  } else if ((length(ind_GOI) == 1)) {
    tmp_mat <- as.matrix(temp.data.k@assays$SCT$scale.data[ind_GOI,])
  }
  
  DefaultAssay(temp.data.k) <- "SCT"
  temp.data.k <- RunPCA(temp.data.k, features = IEGs_list.k, npcs = 15, verbose = FALSE)
  feature.loadings_2 <- temp.data.k@reductions$pca@feature.loadings
  cell.embeddings <- temp.data.k@reductions$pca@cell.embeddings
  num_dim <- dim(cell.embeddings)[2]
  var_exp <- temp.data.k@reductions$pca@stdev^2/temp.data.k@reductions$pca@misc$total.variance*100
  
  tmp_cor_PCA <- matrix(0,nrow=1,ncol=num_dim)
  for (i in 1:num_dim) {
    tmp_cor_PCA[i] = cor(cell.embeddings[,i],tmp_mat)
  }
  ind_PC.SCT = which.max(abs(tmp_cor_PCA))
  
  var_exp.SCT = var_exp[ind_PC.SCT]
  cor_PCA.SCT = tmp_cor_PCA[ind_PC.SCT]
  temp.data.k$AC_PCA_SCT <- sign(cor_PCA.SCT)*cell.embeddings[,ind_PC.SCT]
  
  genes.use <- rownames(feature.loadings_2)
  sdx <- match(genes.use,genes.ref)
  feature.loadings.SCT[k,sdx] <- feature.loadings_2[,ind_PC.SCT]
  PCA_info[k,] <- c(ind_PC.1st,var_exp.1st,cor_PCA.1st,
                    ind_PC.SCT,var_exp.SCT,cor_PCA.SCT)
  
  write.csv(temp.data.k@meta.data[,c("AC_PCA_1st","AC_PCA_SCT")], 
            file = paste0(fpath,temp.fname[k],"_AC.csv"))
}

write.csv(PCA_info, file = "PCA_info.csv")
write.csv(feature.loadings.SCT, file = "feature.loadings.SCT.csv")
write.csv(num.GOI, file = paste0("path/to/",tmp_path,"/num_GOI.csv"))

################################################################################################################
# Calculate activity score (SCT v2) per ROI
tmp_res <- "HANN_AIT21_supertype_id_label"
tmp_path <- "supertype_HANN_SCT_v2_NN"
temp.clusters <- st.df.NN$supertype_id_label

major_IEGs <- base::intersect(IEGs.Tyssowski_1,base::intersect(IEGs.Hrvatin_1,IEGs.Kim))
NN_F.HY_EA <- SetIdent(NN_F.HY_EA, value = tmp_res)
all.genes <- rownames(NN_F.HY_EA)
genes.ref <- base::intersect(all.genes,IEGs_list[[7]])
sdx_GOI.ref <- match(genes.ref,all.genes)
temp.fname <- stringr::str_replace(temp.clusters, "/", "-")

PCA_info <- vector(mode = "list", length = length(roi.levels))
feature.loadings.SCT <- vector(mode = "list", length = length(roi.levels))
for (l in 1:length(roi.levels)) {
  PCA_info[[l]] <- matrix(0,nrow = length(temp.clusters), ncol = 6)
  rownames(PCA_info[[l]]) <- temp.clusters
  colnames(PCA_info[[l]]) <- c("ind_PC_1","PCA_var_exp_1","cor_PCA_1",
                               "ind_PC_SCT","PCA_var_exp_SCT","cor_PCA_SCT")
  
  feature.loadings.SCT[[l]] <- matrix(0,nrow = length(temp.clusters), ncol = length(genes.ref))
  rownames(feature.loadings.SCT[[l]]) <- temp.clusters
  colnames(feature.loadings.SCT[[l]]) <- genes.ref
}

num.GOI <- matrix(0,nrow = length(temp.clusters), ncol = length(roi.levels))
rownames(num.GOI) <- temp.clusters
for (k in 1:length(temp.clusters)) {
  temp.data.k <- subset(NN_F.HY_EA, idents = temp.clusters[k])
  temp.data.k <- SetIdent(temp.data.k, value = 'roi_d')
  for (l in 1:length(roi.levels)) {
    temp.data.l <- subset(temp.data.k, idents = roi.levels[l])
    
    fpath <- file.path(fpath_anal,paste0("path/to/",tmp_path,"/",fname.roi[l],"/"))
    genes.use <- genes.ref[rowSums(as.matrix(temp.data.l@assays$RNA@counts[sdx_GOI.ref,])) > 0]
    
    DefaultAssay(temp.data.l) <- "RNA"
    temp.data.l <- NormalizeData(temp.data.l, verbose = FALSE)
    temp.data.l <- ScaleData(temp.data.l, features = genes.use, vars.to.regress = c("nCount_RNA","percent.mt"), verbose = FALSE)
    temp.data.l <- RunPCA(temp.data.l, features = genes.use, npcs = 15, verbose = FALSE)
    temp.data.l <- JackStraw(temp.data.l, num.replicate = 100, prop.freq = 0.1, verbose = FALSE)
    JS.p.values <- temp.data.l@reductions$pca@jackstraw$empirical.p.values
    
    cell.embeddings <- temp.data.l@reductions$pca@cell.embeddings
    num_dim <- dim(cell.embeddings)[2]
    var_exp <- temp.data.l@reductions$pca@stdev^2/temp.data.l@reductions$pca@misc$total.variance*100
    
    genes.var <- rownames(temp.data.l@assays$RNA@scale.data)
    sdx_GOI <- match(major_IEGs,genes.var)
    ind_GOI <- sdx_GOI[!is.na(sdx_GOI)]
    if (length(ind_GOI)>1) {
      tmp_mat <- colSums(as.matrix(temp.data.l@assays$RNA@scale.data[ind_GOI,]))  
    } else if ((length(ind_GOI) == 1)) {
      tmp_mat <- as.matrix(temp.data.l@assays$RNA@scale.data[ind_GOI,])
    }
    
    tmp_cor_PCA <- matrix(0,nrow=1,ncol=num_dim)
    for (i in 1:num_dim) {
      tmp_cor_PCA[i] = cor(cell.embeddings[,i],tmp_mat)
    }
    ind_PC.1st = which.max(abs(tmp_cor_PCA))
    
    var_exp.1st = var_exp[ind_PC.1st]
    cor_PCA.1st = tmp_cor_PCA[ind_PC.1st]
    temp.data.l$AC_PCA_1st <- sign(cor_PCA.1st)*cell.embeddings[,ind_PC.1st]
    
    IEGs_list.l <- sort(names(which(JS.p.values[,ind_PC.1st] < 0.01)))
    num.GOI[k,l] <- length(IEGs_list.l)
    
    temp.data.l <- SCTransform(temp.data.l, residual.features = IEGs_list.l, vars.to.regress = c("nCount_RNA","percent.mt"), verbose = FALSE)
    genes.SCT <- rownames(temp.data.l@assays$SCT$scale.data)
    sdx_GOI <- match(major_IEGs,genes.SCT)
    ind_GOI <- sdx_GOI[!is.na(sdx_GOI)]
    if (length(ind_GOI)>1) {
      tmp_mat <- colSums(as.matrix(temp.data.l@assays$SCT$scale.data[ind_GOI,]))  
    } else if ((length(ind_GOI) == 1)) {
      tmp_mat <- as.matrix(temp.data.l@assays$SCT$scale.data[ind_GOI,])
    }

    DefaultAssay(temp.data.l) <- "SCT"
    temp.data.l <- RunPCA(temp.data.l, features = IEGs_list.l, npcs = 15, verbose = FALSE)
    feature.loadings_2 <- temp.data.l@reductions$pca@feature.loadings
    cell.embeddings <- temp.data.l@reductions$pca@cell.embeddings
    num_dim <- dim(cell.embeddings)[2]
    var_exp <- temp.data.l@reductions$pca@stdev^2/temp.data.l@reductions$pca@misc$total.variance*100
    
    tmp_cor_PCA <- matrix(0,nrow=1,ncol=num_dim)
    for (i in 1:num_dim) {
      tmp_cor_PCA[i] = cor(cell.embeddings[,i],tmp_mat)
    }
    ind_PC.SCT = which.max(abs(tmp_cor_PCA))
    
    var_exp.SCT = var_exp[ind_PC.SCT]
    cor_PCA.SCT = tmp_cor_PCA[ind_PC.SCT]
    temp.data.l$AC_PCA_SCT <- sign(cor_PCA.SCT)*cell.embeddings[,ind_PC.SCT]
    
    genes.use <- rownames(feature.loadings_2)
    sdx <- match(genes.use,genes.ref)
    feature.loadings.SCT[[l]][k,sdx] <- feature.loadings_2[,ind_PC.SCT]
    PCA_info[[l]][k,] <- c(ind_PC.1st,var_exp.1st,cor_PCA.1st,
                           ind_PC.SCT,var_exp.SCT,cor_PCA.SCT)
    
    write.csv(temp.data.l@meta.data[,c("AC_PCA_1st","AC_PCA_SCT")], 
              file = paste0(fpath,temp.fname[k],"_AC.csv"))
  }
}

for (l in 1:length(roi.levels)) {
  fpath <- file.path(fpath_anal,paste0("csv/Activity_score/",tmp_path,"/",fname.roi[l],"/"))
  write.csv(PCA_info[[l]], file = paste0(fpath,"PCA_info.csv"))
  write.csv(feature.loadings.SCT[[l]], file = paste0(fpath,"feature.loadings.SCT.csv"))
}
write.csv(num.GOI, file = file.path(fpath_anal,paste0("csv/Activity_score/",tmp_path,"/num_GOI.csv")))


