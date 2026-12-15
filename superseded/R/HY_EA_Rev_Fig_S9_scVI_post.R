# HY_EA_Rev_Fig_S9_scVI_post.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# This version read the labels from pred_df.csv of an earlier scVI run (HYEA_v4). The final
# confusion matrices use the Step_4 RF labels: R/HY_EA_Rev_Fig_S9_10_v1.R.
# Extended Data Figs 7-8: confusion matrices of published annotations vs. RF-transferred labels after scVI integration.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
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

pred.df <- read.csv("path/to/pred_df.csv")

#####################################################################################
# confusion matrix (pre)
# 0-HypoMap
hypoMap <- readRDS("RData/HypoMap.rds")
COI <- 'Author_CellType'
fname.HypoMap <- c("Dowsett10xnuc","Flynn10x","CampbellDropseq","ChenDropseq",
                   "Moffit10x","Rupp10x")
bad.cl <- list(c("C0-Slc32a1/Gad1","C23-Pmch/Sst"),
               c("Astrocytes_10","Pericytes_14","Tanycytes_12"),
               c("unassigned(1)","unassigned(2)","NA"),
               c("zothers","Astro","Ependy","Epith1","Macro","Micro","Tany"),
               c("i1:Gaba","i7:Gaba"),
               c("M22.Arx","M23.Sim1|Pou3f2"))
fwidth.HypoMap <- c(12,5,8,8,12,8)
fheight_st.HypoMap <- c(15,15,10,15,20,20)
fheight_cl.HypoMap <- c(48,30,20,30,48,40)
i<-3
hypoMap <- SetIdent(hypoMap, value = "Dataset")  
temp.data <- subset(hypoMap, idents = fname.HypoMap[i])
fname <- paste0("HypoMap_",fname.HypoMap[i])
fwidth = fwidth.HypoMap[i]
fheight_r_st = fheight_st.HypoMap[i]
fheight_r_cl = fheight_cl.HypoMap[i]
Idents(temp.data) <- COI
sdx = match(temp.data@active.ident,bad.cl[[i]])
temp.data <- temp.data[,is.na(sdx)==TRUE]

# 1-Kim_2019 (Male VMH)
fname <- c("Kim_VMH_2019")
batch <- paste0(fname,"_10x_HY_EA")
temp.data <- readRDS(paste0("RData/filtered/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 15
fheight_r_cl <- 25

# 2-Liu_2021 (Female VMH)
fname <- c("Liu_VMH_2021")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 15
fheight_r_cl <- 25

# 3-Affinati10x_2021 (GSE172204)
fname <- c("Affinati10x_2021")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
Idents(temp.data) <- "Cell_type"
temp.data <- subset(temp.data, idents = "Neuron")
fwidth = 8
COI <- 'VMH_cluster'
fheight_r_st <- 10
fheight_r_cl <- 20

# 4-Welch_BNST_2019
fname <- c("Welch_BNST_2019")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 25
fheight_r_cl <- 45

# 5-Knoedler_BNST_2022
fname <- c("Knoedler_BNST_2022")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 15
fheight_r_cl <- 35

# 6-Knoedler_MeA_2022
fname <- c("Knoedler_MeA_2022")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 20
fheight_r_cl <- 40

# 7-Knoedler_POA_2022
fname <- c("Knoedler_POA_2022")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 20
fheight_r_cl <- 40

# 8-Knoedler_VMH_2022
fname <- c("Knoedler_VMH_2022")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 10
fheight_r_cl <- 20

# 9-Chen_2019 (MeA)
fname <- "Chen_MeA_2019"
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 6
COI <- 'Author_CellType'
fheight_r_st <- 15
fheight_r_cl <- 30
Idents(temp.data) <- COI
sdx = match(temp.data@active.ident,c("01_Chen_MeA","10_Chen_MeA"))
temp.data <- temp.data[,is.na(sdx)==TRUE]

# 10-Xu_2020 (PVN)
fname <- "Xu_PVN_2020"
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 6
COI <- 'Author_CellType'
fheight_r_st <- 5
fheight_r_cl <- 10

# 11-O'Leary_2022 (CEA)
fname <- "OLeary_CEA_2022"
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 4
COI <- 'Author_CellType'
fheight_r_st <- 5
fheight_r_cl <- 10

# 12-Hrvatin_2020 (Preoptic)
fname <- "Hrvatin_Preoptic_2020"
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 20
fheight_r_cl <- 45

#####################################################################################
# confusion matrix (post)
sdx <- match(temp.data$WB_cluster_id,select.cl.HY_EA, nomatch = 0)
ind_cell = which(sdx > 0)
temp.data <- temp.data[,ind_cell]

all.cells <- colnames(temp.data@assays$RNA@counts)
sdx = match(all.cells,pred.df$X)
temp.data$rf_AIT21 <- pred.df$rf_AIT21[sdx]

ref.cl = temp.data$rf_AIT21
fname.ref <- "rf_AIT21"
query.cl = as.factor(temp.data@meta.data[,COI])
names(query.cl) = names(ref.cl)
ind_cell = which(query.cl != "")
ref.cl = ref.cl[ind_cell]
query.cl = query.cl[ind_cell]
# table(query.cl)

# option-1
ref.level='supertype'
fheight = 30
fheight_r = fheight_r_st
ref.cl.df = cl.df.HY_EA
# option-2
ref.level='cluster'
fheight = 48
fheight_r = fheight_r_cl
ref.cl.df = cl.df.HY_EA

id_str = paste0(ref.level, "_id")
label_str = paste0(ref.level, "_label")
id_label_str = paste0(ref.level, "_id_label")

ref.cl.df = as.data.frame(ref.cl.df)
new.ref.cl = ref.cl.df[match(ref.cl, ref.cl.df$cl), id_str]
names(new.ref.cl) = names(ref.cl)

cl.df = data.frame(cl=ref.cl.df[, id_str],
                   cluster_label = ref.cl.df[, id_label_str])
cl.df = unique(cl.df)
rownames(cl.df) = cl.df$cl
cm <- compare_annotate(query.cl, new.ref.cl, cl.df, 
                       rename=F, reorder=F, do.droplevels = FALSE)
# cm$g
ggsave(cm$g + ggtitle(paste0(fname,"_",COI,' vs HY-EA_scVI_RF_',ref.level)),
       file=paste0("confusion_matrix/",fname.ref,"/",fname.ref,"_",fname,"_",COI,"_",ref.level,".pdf"),height=fheight, width=fwidth)
# dev.off()

cm <- compare_annotate(query.cl, new.ref.cl, cl.df, rename=F)
ggsave(cm$g + ggtitle(paste0(fname,"_",COI,' vs HY-EA_scVI_RF_',ref.level)),
       file=paste0("confusion_matrix/",fname.ref,"/",fname.ref,"_",fname,"_",COI,"_",ref.level,"_reduced.pdf"),height=fheight_r, width=fwidth)

