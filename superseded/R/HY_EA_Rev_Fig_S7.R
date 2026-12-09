# HY_EA_Rev_Fig_S7.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# This version computed the mapping-quality z-scores with RANN::nn2 and correlation distance
# on all datasets pooled. The final z-scores are computed per query dataset with HNSW search in
# R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R.
# Extended Data Fig. 7: scVI integration diagnostics.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(matrixStats)
library(ggfun)
library(ggraph)
library(igraph)
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)
library(BoardGames)
library(tidyr)
library(parallel)
library(bigstatsr)
library(BiocNeighbors)
library(sna)
library(hrbrthemes)
options(stringsAsFactors = FALSE)

#==============================================================================
# Load the data & additional functions

load("comb.dat.rda")
load("cl.group.rda")

source("group_dot_plot_legend.R")
source("modified_add_group_xpos.R")
source("plot_constellation.R")
source("umap.R")
devtools::source_gist("https://gist.github.com/cvanvelt/e0e48336f01c49aa616aaab4abf997d8")

# confusion matrix - subclass (pre)
fpath_scVI = file.path(fpath_out,"External data")

pred.df <- read.csv(file.path(fpath_scVI,"scVI/HYEA_UMAPs_v4/pred_df.csv"))
pred.df.AIT21 <- read.csv("path/to/rf_y_pred_AIT21_prob.csv")
rd = as.data.frame(read.csv("path/to/X_scVI.csv"), header=T)
rd.sample_id = rd[,1]; rd.dat = rd[,-1]

#####################################################################################
# external data QC (e.g. gene.counts, qc.score, )
load("rm.genes.rda")

library(reticulate)
library(anndata)
# use_condaenv("<your-conda-env>")   # NOTE: set your own reticulate conda env
adata <- anndata::read_h5ad("path/to/AIT21_HY_EA_v2.h5ad")
samp.dat <- adata$obs
mat <- adata$X
mat <- Matrix::t(mat)
mat <- as(mat, "CsparseMatrix")
ref_AIT21.v2 <- CreateSeuratObject(mat, meta.data = samp.dat)
rm(adata)

adata <- anndata::read_h5ad("path/to/AIT21_HY_EA_v3.h5ad")
samp.dat <- adata$obs
mat <- adata$X
mat <- Matrix::t(mat)
mat <- as(mat, "CsparseMatrix")
ref_AIT21.v3 <- CreateSeuratObject(mat, meta.data = samp.dat)
rm(adata)

fname <- c("Chen_MeA_2019","Knoedler_MeA_2022","Welch_BNST_2019","Knoedler_BNST_2022","OLeary_CEA_2022",
           "Moffit10x","Knoedler_POA_2022","Hrvatin_Preoptic_2020","wenDropseq","Wen10x","Morris10x",
           "RossiDropseq","Mickelsen10x","CampbellDropseq","Dowsett10xnuc","Rupp10x",
           "Kim_VMH_2019","Liu_VMH_2021","Affinati10x_2021","Knoedler_VMH_2022","Xu_PVN_2020","Flynn10x",
           "ChenDropseq","KimDev10x","RomanovDev10x","Mousebrainorg10x","LeeDropseq")
fname_new <- c("Chen_MEA_2019","Knoedler_MEA_2022","Welch_BST_2019","Knoedler_BST_2022",
               "OLeary_CEA_2022","Moffit_POA_2018","Knoedler_POA_2022","Hrvatin_POA_2020",
               "Wen_SCH_2020_Dropseq","Wen_SCH_2020_10x","Morris_SCH_2021",
               "Rossi_LH_2019","Mickelsen_LH_2019","Campbell_ARH_2017","Dowsett_HY_2021","Rupp_ARH_DMH_VMH_2023",
               "Kim_VMH_2019","Liu_VMH_2021","Affinati_VMH_2021","Knoedler_VMH_2022","Xu_PVH_2020","Flynn_MBO_2020",
               "Chen_HY_2017","Zeisel_HY_2018","Lee_HY_2019","Kim_HY_Dev_2020","Romanov_HY_Dev_2020")

list.data <- vector(mode = "list", length = length(fname))
list.rf_AIT21 = list.data; list.cell_id = list.data; list.nFeature_RNA = list.data
list.qc.score = list.data; list.rf_AIT21.prob = list.data; list.rf_AIT21.prob_sc = list.data;
list.rf_AIT21.prob_st = list.data; list.Dataset_new = list.data

pred.df.AIT21_sc = matrix(0,nrow=nrow(pred.df.AIT21),ncol=length(select.sc.HY_EA))
rownames(pred.df.AIT21_sc) = pred.df.AIT21$X
for (i in 1:length(select.sc.HY_EA)) {
  cl <- cl.df %>% filter(subclass_id %in% select.sc.HY_EA[i]) %>% pull(cl)
  tmp.sc <- as.matrix(pred.df.AIT21[,paste0("X",cl)])
  pred.df.AIT21_sc[,i] = rowSums(tmp.sc)
}

pred.df.AIT21_st = matrix(0,nrow=nrow(pred.df.AIT21),ncol=length(select.st.HY_EA))
rownames(pred.df.AIT21_st) = pred.df.AIT21$X
for (i in 1:length(select.st.HY_EA)) {
  cl <- cl.df %>% filter(supertype_id %in% select.st.HY_EA[i]) %>% pull(cl)
  tmp.st <- as.matrix(pred.df.AIT21[,paste0("X",cl)])
  pred.df.AIT21_st[,i] = rowSums(tmp.st)
}

for (i in 1:length(fname)) {
  temp.data <- readRDS(paste0("path/to/",fname[i],".rds"))
  sdx <- match(temp.data$WB_cluster_id,select.cl.HY_EA, nomatch = 0)
  ind_cell = which(sdx > 0)
  temp.data <- temp.data[,ind_cell]
  
  all.cells <- Cells(temp.data)
  sdx = match(all.cells,pred.df$X)
  temp.data$rf_AIT21 <- pred.df$rf_AIT21[sdx]
  
  sdx = match(all.cells,pred.df.AIT21$X)
  mat <- rowMaxs(as.matrix(pred.df.AIT21[sdx,2:ncol(pred.df.AIT21)]))
  names(mat) <- all.cells
  temp.data$rf_AIT21.prob <- mat
  mat <- rowMaxs(as.matrix(pred.df.AIT21_sc[sdx,]))
  names(mat) <- all.cells
  temp.data$rf_AIT21.prob_sc <- mat
  mat <- rowMaxs(as.matrix(pred.df.AIT21_st[sdx,]))
  names(mat) <- all.cells
  temp.data$rf_AIT21.prob_st <- mat
  
  norm.data <- logCPM(temp.data[["RNA"]]$counts)
  rm.genes.new <- c("Atp5mpl")
  qc.genes = union(rm.genes,rm.genes.new)
  all.genes = Features(temp.data[["RNA"]])
  gdx = match(intersect(all.genes, qc.genes), all.genes)
  MMM = norm.data[gdx,]
  qc.score = apply(MMM, 2, sum)
  sdx = match(colnames(norm.data), Cells(temp.data))
  temp.data@meta.data$qc.score <- qc.score[sdx]

  temp.data$Dataset_new <- fname_new[i]
  list.Dataset_new[[i]] = paste0(sprintf('%02d',i),"_",temp.data$Dataset_new)
  
  list.data[[i]] = temp.data
  list.rf_AIT21[[i]] = temp.data$rf_AIT21
  list.cell_id[[i]] = all.cells
  list.nFeature_RNA[[i]] = temp.data$nFeature_RNA
  list.qc.score[[i]] = temp.data$qc.score
  list.rf_AIT21.prob[[i]] = temp.data$rf_AIT21.prob
  list.rf_AIT21.prob_sc[[i]] = temp.data$rf_AIT21.prob_sc
  list.rf_AIT21.prob_st[[i]] = temp.data$rf_AIT21.prob_st
}

xlabels = c("scRNA-seq(ref): 10x_v2","scRNA-seq(ref): 10x_v3","Behavior + Multiome",unique(unlist(list.Dataset_new)))

sdx = match(Cells(Neuron_F.HY_EA),pred.df.AIT21$X)
mat <- rowMaxs(as.matrix(pred.df.AIT21[sdx,2:ncol(pred.df.AIT21)]))
names(mat) <- Cells(Neuron_F.HY_EA)
Neuron_F.HY_EA$rf_AIT21.prob <- mat
mat <- rowMaxs(as.matrix(pred.df.AIT21_sc[sdx,]))
names(mat) <- Cells(Neuron_F.HY_EA)
Neuron_F.HY_EA$rf_AIT21.prob_sc <- mat
mat <- rowMaxs(as.matrix(pred.df.AIT21_st[sdx,]))
names(mat) <- Cells(Neuron_F.HY_EA)
Neuron_F.HY_EA$rf_AIT21.prob_st <- mat

list_ref.cell_id <- vector(mode = "list", length = 3)
list_ref.nFeature_RNA = list_ref.cell_id; list_ref.Dataset_new = list_ref.cell_id; 
list_ref.rf_AIT21.prob = list_ref.cell_id; list_ref.rf_AIT21.prob_sc = list_ref.cell_id; list_ref.rf_AIT21.prob_st = list_ref.cell_id;        

list_ref.cell_id[[1]] = Cells(ref_AIT21.v2)
list_ref.cell_id[[2]] = Cells(ref_AIT21.v3)
list_ref.cell_id[[3]] = Cells(Neuron_F.HY_EA)

list_ref.nFeature_RNA[[1]] = ref_AIT21.v2$nFeature_RNA
list_ref.nFeature_RNA[[2]] = ref_AIT21.v3$nFeature_RNA
list_ref.nFeature_RNA[[3]] = Neuron_F.HY_EA$nFeature_RNA

list_ref.Dataset_new[[1]] = matrix(xlabels[1],nrow = ncol(ref_AIT21.v2),ncol = 1)
list_ref.Dataset_new[[2]] = matrix(xlabels[2],nrow = ncol(ref_AIT21.v3),ncol = 1)
list_ref.Dataset_new[[3]] = matrix(xlabels[3],nrow = ncol(Neuron_F.HY_EA),ncol = 1)

list_ref.rf_AIT21.prob[[1]] = matrix(NA,nrow = ncol(ref_AIT21.v2),ncol = 1)
list_ref.rf_AIT21.prob[[2]] = matrix(NA,nrow = ncol(ref_AIT21.v3),ncol = 1)
list_ref.rf_AIT21.prob[[3]] = Neuron_F.HY_EA$rf_AIT21.prob

list_ref.rf_AIT21.prob_sc[[1]] = matrix(NA,nrow = ncol(ref_AIT21.v2),ncol = 1)
list_ref.rf_AIT21.prob_sc[[2]] = matrix(NA,nrow = ncol(ref_AIT21.v3),ncol = 1)
list_ref.rf_AIT21.prob_sc[[3]] = Neuron_F.HY_EA$rf_AIT21.prob_sc

list_ref.rf_AIT21.prob_st[[1]] = matrix(NA,nrow = ncol(ref_AIT21.v2),ncol = 1)
list_ref.rf_AIT21.prob_st[[2]] = matrix(NA,nrow = ncol(ref_AIT21.v3),ncol = 1)
list_ref.rf_AIT21.prob_st[[3]] = Neuron_F.HY_EA$rf_AIT21.prob_st

meta.qc <- data.frame(nFeature_RNA=c(unlist(list_ref.nFeature_RNA),unlist(list.nFeature_RNA)),
                      Dataset_new=c(unlist(list_ref.Dataset_new),unlist(list.Dataset_new)),
                      rf_AIT21.prob=c(unlist(list_ref.rf_AIT21.prob),unlist(list.rf_AIT21.prob)),
                      rf_AIT21.prob_sc=c(unlist(list_ref.rf_AIT21.prob_sc),unlist(list.rf_AIT21.prob_sc)),
                      rf_AIT21.prob_st=c(unlist(list_ref.rf_AIT21.prob_st),unlist(list.rf_AIT21.prob_st)))
meta.qc$Dataset_new <- factor(meta.qc$Dataset_new, levels=xlabels)

#####################################################################################
ggplot(meta.qc, aes(x=Dataset_new, y=nFeature_RNA, fill=Dataset_new)) +
  geom_violin(width=1.1, linewidth=0.5) +
  scale_fill_viridis(discrete = TRUE) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  # scale_fill_manual(values=sclass.df$subclass_color[match(select.sc.HY_EA,sclass.df$subclass_id)]) +
  ylim(0,10000) +
  xlab("dataset") 

ggplot(meta.qc, aes(x=Dataset_new, y=rf_AIT21.prob_st, fill=Dataset_new)) +
  geom_violin(width=1.1, linewidth=0.5) +
  scale_fill_viridis(discrete = TRUE) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  # scale_fill_manual(values=sclass.df$subclass_color[match(select.sc.HY_EA,sclass.df$subclass_id)]) +
  # ylim(0,10000) +
  xlab("dataset") 

#####################################################################################
cl.res <- "supertype"

selected_label = paste0(cl.res,"_id_label")
ref.sample_id = c(list_ref.cell_id[[1]],list_ref.cell_id[[2]])
query.sample_id = c(unlist(list_ref.cell_id),unlist(list.cell_id))

sdx = match(query.sample_id,pred.df$X)
query.cl <- pred.df$rf_AIT21[sdx]

sdx = match(query.cl,cl.df$cl) #length(which(is.na(sdx)==T))
query.id_label = as.matrix(cl.df[sdx,selected_label])
names(query.id_label) = query.sample_id

ref.id_label = anno.df.all[match(ref.sample_id, anno.df.all$sample_id), selected_label]
names(ref.id_label) = ref.sample_id

query.scVI = as.matrix(rd.dat[match(query.sample_id, rd.sample_id),])
rownames(query.scVI) = query.sample_id

#####################################################################################
source("cal_knn_avg_zscore_dist2cl_centroid_util_DW.R")

# knn pre-calculated?
fname = "HY_EA_all.knn.result_new.rda"
if (file.exists(fname)) {
  load(fname)
} else {
  knn.result <- RANN::nn2(data=query.scVI, k=15)
  save(knn.result, file=fname)
}
# my.knn.index = knn.result$nn.idx
my.knn.index = fname
# rownames(my.knn.index) = query.sample_id

# run cal_knn_avg_dis2cl_centroid
fname = paste0("HY_EA_all..knn_avg_zscore.",cl.res,"_ref.centroid_new.rda")
ref.rd = as.matrix(rd.dat[match(ref.sample_id, rd.sample_id),])
ref.cl.new = ref.id_label

ref.cl.centroid = unlist(apply(ref.rd, 2, function(x, y) {
  tmp=aggregate(x, list(y), mean) ;
  out=tmp$x ;
  names(out)=tmp$Group.1 ;
  return(out)
}, ref.cl.new))

knn_avg_zscore_cor = 
  cal_knn_avg_zscore_dist(ref.cl.centroid, query.scVI, query.id_label, selected_label, cl.df, knn.index=my.knn.index, 
                          dist_method="cor", zlabel=selected_label, K=15)
save(knn_avg_zscore_cor, file=fname)

#####################################################################################
# new
fname = paste0("HY_EA_all.knn_avg_zscore.",cl.res,"_ref.centroid_new.rda")
load(fname)
# view(knn_avg_zscore_cor)

sdx = match(knn_avg_zscore_cor$sample_id,query.sample_id)
knn_avg_zscore_cor = knn_avg_zscore_cor[sdx,]
meta.qc$raw.dist = knn_avg_zscore_cor$raw.dist
meta.qc$raw.zscore = knn_avg_zscore_cor$raw.zscore
meta.qc$avg.zscore = knn_avg_zscore_cor$avg.zscore

ggplot(meta.qc, aes(x=Dataset_new, y=avg.zscore, fill=Dataset_new)) +
  geom_violin(width=1.1, linewidth=0.5) +
  scale_fill_viridis(discrete = TRUE) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  # ylim(0,10000) +
  xlab("dataset") 

temp.data = as.data.frame(matrix(0,nrow=length(xlabels),ncol=3))
colnames(temp.data) = c("nFeature_RNA","avg.zscore","Dataset_new")
for (i in 1:length(xlabels)) {
  ind = which(meta.qc$Dataset_new == xlabels[i])
  temp.meta = meta.qc[ind,]
  temp.data[i,1] = median(temp.meta$nFeature_RNA)
  temp.data[i,2] = median(temp.meta$avg.zscore)
  temp.data[i,3] = as.character(temp.meta$Dataset_new[1])
}
temp.data$Dataset_new <- factor(temp.data$Dataset_new, levels=xlabels)

cor.test(temp.data$nFeature_RNA,temp.data$avg.zscore,method = 'pearson')  

ggplot(temp.data, aes(x=nFeature_RNA, y=avg.zscore, color=Dataset_new)) +
  geom_point(size=2.5) +
  scale_color_viridis(discrete = TRUE) +
  # scale_x_discrete(drop=FALSE,limits=c(),breaks=)
  geom_text(aes(label=Dataset_new), size=2) + 
  geom_smooth(method=lm, linetype="dashed", color="red", fill="lightblue", alpha=0.3, linewidth=0.5) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 0, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  # ylim(0,10000) +
  xlab("nFeature_RNA") 


  