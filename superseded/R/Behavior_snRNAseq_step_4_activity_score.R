# Behavior_snRNAseq_step_4_activity_score.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# The final activity scores are computed by
# R/final_revision/4_activity_score/Step_6_AS_benchmarking_v3.R and tested with Matlab/AS_v2.
# Behavior + snRNA-seq pipeline, step 4: IEG activity-score analysis.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(tidymodels)
library(patchwork)
library(mixOmics)
library(plsmod)
library(vioplot)
library(ggpubr)
library(AUCell)
library(GSEABase)
library(UCell)

library(sctransform)

IEGs_list <- list("rPRG_T" = IEGs.Tyssowski_1, "rPRG_H" = IEGs.Hrvatin_1, "IEG_Kim" = IEGs.Kim,
                  "rPRG_T_dPRG_T" = union(IEGs.Tyssowski_1,IEGs.Tyssowski_2),
                  "rPRG_T_rPRG_H" = union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),
                  "rPRG_T_rPRG_H_dPRG_T" = union(union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),IEGs.Tyssowski_2),
                  "rPRG_T_rPRG_H_IEG_Kim" = union(union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),IEGs.Kim),
                  "rPRG_T_rPRG_H_dPRG_T_IEG_Kim" = union(union(union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),IEGs.Tyssowski_2),IEGs.Kim))
fname_IEGs <- c("rPRG_T","rPRG_H","IEG_Kim",
                "rPRG_T_dPRG_T","rPRG_T_rPRG_H","rPRG_T_rPRG_H_dPRG_T",
                "rPRG_T_rPRG_H_IEG_Kim","rPRG_T_rPRG_H_dPRG_T_IEG_Kim")
m<-3
load("path/to/Neuron_F.HY_EA_AIT21.rda")

################################################################################################################
# Calculate activity score (final; sctransform + PCA)
tmp_res <- paste0(type.levels[m],"_AIT21_supertype_id_label")
tmp_path <- paste0("supertype_",type.levels[m],"_SCT_v2")
temp.clusters <- st.df.act$supertype_id_label

major_IEGs <- base::intersect(IEGs.Tyssowski_1,base::intersect(IEGs.Hrvatin_1,IEGs.Kim))
Neuron_F.HY_EA <- SetIdent(Neuron_F.HY_EA, value = tmp_res)
all.genes <- rownames(Neuron_F.HY_EA)
temp.fname <- stringr::str_replace(temp.clusters, "/", "-")

meta_PCA <- c("ind_PC_1","PCA_var_exp_1","cor_PCA_1","ind_PC_SCT","PCA_var_exp_SCT","cor_PCA_SCT")
PCA_info <- matrix(0,nrow = length(temp.clusters), ncol = length(meta_PCA))
rownames(PCA_info) <- temp.clusters
colnames(PCA_info) <- meta_PCA
  
genes.ref <- base::intersect(all.genes,genes.IEGs)
sdx_genes.ref <- match(genes.ref,all.genes)
feature.loadings.SCT <- matrix(0,nrow = length(temp.clusters), ncol = length(genes.ref))
rownames(feature.loadings.SCT) <- temp.clusters
colnames(feature.loadings.SCT) <- genes.ref

corr_AC <- matrix(0,nrow = length(temp.clusters), ncol = 4)
num.GOI <- matrix(0,nrow = length(temp.clusters), ncol = 1)
rownames(num.GOI) <- temp.clusters
fpath <- file.path(fpath_anal,paste0("path/to/",tmp_path,"/Final/"))
for (k in 1:length(temp.clusters)) {
  temp.data.k <- subset(Neuron_F.HY_EA, idents = temp.clusters[k])
  temp.data.k <- NormalizeData(temp.data.k, verbose = FALSE)
  
  genes.use <- genes.ref[rowSums(as.matrix(temp.data.k@assays$RNA@counts[sdx_genes.ref,])) > 0]
    
  DefaultAssay(temp.data.k) <- "RNA"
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
    
  genes.IEG.k <- sort(names(which(JS.p.values[,ind_PC.1st] < 0.01)))
  num.GOI[k] <- length(genes.IEG.k)

  temp.data.k <- SCTransform(temp.data.k, residual.features = genes.IEG.k, vars.to.regress = c("nCount_RNA","percent.mt"), verbose = FALSE)
  genes.SCT <- rownames(temp.data.k@assays$SCT$scale.data)
  sdx_GOI <- match(major_IEGs,genes.SCT)
  ind_GOI <- sdx_GOI[!is.na(sdx_GOI)]
  if (length(ind_GOI)>1) {
    tmp_mat <- colSums(as.matrix(temp.data.k@assays$SCT$scale.data[ind_GOI,]))  
  } else if ((length(ind_GOI) == 1)) {
    tmp_mat <- as.matrix(temp.data.k@assays$SCT$scale.data[ind_GOI,])
  }
  
  DefaultAssay(temp.data.k) <- "SCT"
  temp.data.k <- RunPCA(temp.data.k, features = genes.IEG.k, npcs = 15, verbose = FALSE)
  feature.loadings <- temp.data.k@reductions$pca@feature.loadings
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
  temp.data.k$AC_SCT_PCA <- sign(cor_PCA.SCT)*cell.embeddings[,ind_PC.SCT]
  
  plot1 <- FeatureScatter(temp.data.k, feature1 = "AC_SCT_PCA", feature2 = "Fos") + NoLegend()
  plot2 <- FeatureScatter(temp.data.k, feature1 = "AC_SCT_PCA", feature2 = "Egr1") + NoLegend()
  plot3 <- FeatureScatter(temp.data.k, feature1 = "AC_SCT_PCA", feature2 = "Nr4a1") + NoLegend()
  plot4 <- FeatureScatter(temp.data.k, feature1 = "AC_SCT_PCA", feature2 = "Junb") + NoLegend()
  # plot1 + plot2 + plot3 + plot4
  corr_AC[k,1] <- plot1$labels$title
  corr_AC[k,2] <- plot2$labels$title
  corr_AC[k,3] <- plot3$labels$title
  corr_AC[k,4] <- plot4$labels$title
    
  genes.use <- rownames(feature.loadings)
  sdx <- match(genes.use,genes.ref)
  feature.loadings.SCT[k,sdx] <- feature.loadings[,ind_PC.SCT]
  PCA_info[k,] <- c(ind_PC.1st,var_exp.1st,cor_PCA.1st,ind_PC.SCT,var_exp.SCT,cor_PCA.SCT)
    
  write.csv(temp.data.k@meta.data[,c("AC_PCA_1st","AC_SCT_PCA")], 
            file = paste0(fpath,temp.fname[k],"_AC.csv"))
}

write.csv(PCA_info, file = paste0(fpath,"PCA_info.csv"))
write.csv(feature.loadings.SCT, file = paste0(fpath,"feature.loadings.SCT.csv"))
write.csv(num.GOI, file = paste0(fpath,"num_GOI.csv"))
write.csv(corr_AC, file = paste0(fpath,"corr_AC.csv"))

################################################################################################################
# Activity score benchmarking
tmp_res <- paste0(type.levels[m],"_AIT21_supertype_id_label")
tmp_path <- paste0("supertype_",type.levels[m])
temp.clusters <- st.df.act$supertype_id_label

Neuron_F.HY_EA <- SetIdent(Neuron_F.HY_EA, value = tmp_res)
all.genes <- rownames(Neuron_F.HY_EA)
temp.fname <- stringr::str_replace(temp.clusters, "/", "-")

meta_PCA <- c("ind_PC_2","PCA_var_exp_2","cor_PCA_2",
              "ind_PC_SCT","PCA_var_exp_SCT","cor_PCA_SCT","ind_comp","cor_PLS")
PCA_PLS_info <- vector(mode = "list", length = length(IEGs_list))
feature.loadings.SCT <- vector(mode = "list", length = length(IEGs_list))
for (l in 1:length(IEGs_list)) {  
  PCA_PLS_info[[l]] <- matrix(0,nrow = length(temp.clusters), ncol = length(meta_PCA))
  rownames(PCA_PLS_info[[l]]) <- temp.clusters
  colnames(PCA_PLS_info[[l]]) <- meta_PCA
  
  genes.ref <- base::intersect(all.genes,IEGs_list[[l]])
  feature.loadings.SCT[[l]] <- matrix(0,nrow = length(temp.clusters), ncol = length(genes.ref))
  rownames(feature.loadings.SCT[[l]]) <- temp.clusters
  colnames(feature.loadings.SCT[[l]]) <- genes.ref
}
feature.loadings.noSCT <- feature.loadings.SCT

for (l in 1:length(IEGs_list)) {
  fpath <- paste0(fpath_anal,"/csv/Activity_score/",tmp_path,"/",fname_IEGs[l])
  fpath.IEG <- paste0(fpath_anal,"/csv/Activity_score/IEG_filtered/",fname_IEGs[l])
  if(!file.exists(fpath)) dir.create(fpath)  
  genes.ref <- base::intersect(all.genes,IEGs_list[[l]])

  for (k in 1:length(temp.clusters)) {
    temp.data.k <- subset(Neuron_F.HY_EA, idents = temp.clusters[k])
    temp.data.k <- NormalizeData(temp.data.k, verbose = FALSE)
    tmp = read.csv(paste0(fpath.IEG,"/IEG_filered_",temp.fname[k],".csv"), header = T)
    genes.IEG.k = tmp[,2]
    
    # noSCT + PCA
    temp.data.k <- ScaleData(temp.data.k, features = genes.IEG.k, 
                             vars.to.regress = c("nCount_RNA","percent.mt"), verbose = FALSE)
    temp.data.k <- RunPCA(temp.data.k, features = genes.IEG.k, npcs = 50, verbose = FALSE)
    
    feature.loadings_1 <- temp.data.k@reductions$pca@feature.loadings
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
    ind_PC.2nd = which.max(abs(tmp_cor_PCA))
    
    var_exp.2nd = var_exp[ind_PC.2nd]
    cor_PCA.2nd = tmp_cor_PCA[ind_PC.2nd] 
    temp.data.k$AC_noSCT_PCA <- sign(cor_PCA.2nd)*cell.embeddings[,ind_PC.2nd]
    
    # SCT + PCA
    temp.data.k <- SCTransform(temp.data.k, residual.features = genes.IEG.k, vars.to.regress = c("nCount_RNA","percent.mt"), verbose = FALSE)
    genes.SCT <- rownames(temp.data.k@assays$SCT$scale.data)
    sdx_GOI <- match(major_IEGs,genes.SCT)
    ind_GOI <- sdx_GOI[!is.na(sdx_GOI)]
    if (length(ind_GOI)>1) {
      tmp_mat <- colSums(as.matrix(temp.data.k@assays$SCT$scale.data[ind_GOI,]))  
    } else if ((length(ind_GOI) == 1)) {
      tmp_mat <- as.matrix(temp.data.k@assays$SCT$scale.data[ind_GOI,])
    }
    
    DefaultAssay(temp.data.k) <- "SCT"
    temp.data.k <- RunPCA(temp.data.k, features = genes.IEG.k, npcs = 15, verbose = FALSE)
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
    temp.data.k$AC_SCT_PCA <- sign(cor_PCA.SCT)*cell.embeddings[,ind_PC.SCT]
    
    # SCT + sPLS-DA
    temp.data <- temp.data.k@assays$SCT@scale.data
    temp.data <- t(temp.data) %>%
      as.data.frame()
    temp.data$cell_barcode <- rownames(temp.data)
    temp.data$Exp_con <- factor(temp.data.k$Exp_con)
    
    set.seed(123)
    pls_recipe <- 
      recipe(formula = Exp_con ~ ., data = temp.data) %>%
      update_role(cell_barcode, new_role = "ID") %>%
      step_pls(outcome = "Exp_con") %>%
      step_zv(all_predictors())
    
    # Note that using tidymodels_prefer() will resulting getting parsnip::pls() instead of mixOmics::pls() when simply running pls().
    tidymodels_prefer()
    
    pls_spec <- pls(num_comp = 6, predictor_prop = 1/10) %>% 
      set_mode("classification") %>% 
      set_engine("mixOmics")
    
    pls_workflow <- workflow() %>% 
      add_recipe(pls_recipe) %>% 
      add_model(pls_spec)
    
    pls_fit <- fit(pls_workflow, data = temp.data)
    tmp_PLS <- pls_fit$fit$fit$fit$variates$X
    tmp_cor_PLS <- matrix(0,nrow=1,ncol=dim(tmp_PLS)[2])
    for (i in 1:dim(tmp_PLS)[2]) {
      tmp_cor_PLS[i] = cor(tmp_mat,tmp_PLS[,i])
      # tmp_cor_PLS[i] = cor(temp.data.k$AC_PCA,tmp_PLS[,i])
    }
    ind_comp <- which.max(abs(tmp_cor_PLS))
    tmp <- sign(tmp_cor_PLS[ind_comp])*tmp_PLS[,ind_comp]
    names(tmp) <- colnames(temp.data.k)
    temp.data.k$AC_SCT_sPLS <- tmp
    
    tmp <- tidy(pls_fit) %>%
      # filter(!term %in% Behav.levels) %>%
      filter(component == ind_comp, value !=0) %>%
      arrange(desc(abs(value))) 
    tmp$value <- sign(tmp_cor_PLS[ind_comp])*tmp$value
    tmp <- tmp %>% arrange(desc(value))
    # view(tmp)
    
    genes.use <- rownames(feature.loadings_1)
    sdx <- match(genes.use,genes.ref)
    feature.loadings.noSCT[[l]][k,sdx] <- feature.loadings_1[,ind_PC.2nd]
    genes.use <- rownames(feature.loadings_2)
    sdx <- match(genes.use,genes.ref)
    feature.loadings.SCT[[l]][k,sdx] <- feature.loadings_2[,ind_PC.SCT]
    PCA_PLS_info[[l]][k,] <- c(ind_PC.2nd,var_exp.2nd,cor_PCA.2nd,
                               ind_PC.SCT,var_exp.SCT,cor_PCA.SCT,ind_comp,tmp_cor_PLS[ind_comp])
    
    # SCT + AUCell or UCells
    geneSets <- GeneSet(genes.use, setName="IEGs")
    counts <- GetAssayData(temp.data.k, layer = "counts")
    cells_AUC <- AUCell_run(counts,geneSets)
    temp.data.k$AC_SCT_AUCell <- getAUC(cells_AUC)
    
    Idents(temp.data.k) <- "Exp_con"
    temp.data.k <- AddModuleScore_UCell(temp.data.k, features = list("AC" = genes.IEG.k), 
                                        name = "_SCT_UCell", ncores = 16)
    
    write.csv(temp.data.k@meta.data[,c("AC_noSCT_PCA","AC_SCT_PCA","AC_SCT_sPLS","AC_SCT_AUCell","AC_SCT_UCell")], 
              file = paste0(fpath,"/",temp.fname[k],"_AC.csv"))
    write.csv(tmp, file = paste0(fpath,"/",temp.fname[k],"_sPLS_DA.csv"))
  }
  write.csv(PCA_PLS_info[[l]], file = paste0(fpath,"/PCA_PLS_info.csv"))
  write.csv(feature.loadings.SCT[[l]], file = paste0(fpath,"/feature.loadings.SCT.csv"))
  write.csv(feature.loadings.noSCT[[l]], file = paste0(fpath,"/feature.loadings.noSCT.csv"))
}

