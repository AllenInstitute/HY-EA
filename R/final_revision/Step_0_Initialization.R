.libPaths(c("/usr/local/lib/R/site-library" ,"/usr/local/lib/R/library",   # NOTE: run lines 1-105 at the start of each R session, before the Step scripts (see README)
            "path/to/R/4.3"))   # NOTE: set to your R library folders
library(data.table)
library(arrow)
library(Matrix)
library(Seurat)
library(dplyr)
library(ggplot2)
library(pracma)
library(tidyverse)
library(scrattch.hicat)
library(scrattch.vis)
library(scrattch.bigcat)
library(dittoSeq)
options(stringsAsFactors = FALSE)

library(reticulate)
use_condaenv('cirro38', required = TRUE)   # NOTE: conda env that reticulate uses (Step_3: anndata, Scanpy; Step_4: run_RF.py with scikit-learn and imbalanced-learn)

Mapping_DIR <- "path/to/Mapping/results/"   # NOTE: HANN mapping results (Step_1 sets its own Mapping_DIR at line 73)
fpath_out <- "path/to/2023_HY-EA/submission_2"   # NOTE: earlier project folder (MERFISH and CCF tables read below)
fpath_out_new <- "path/to/2023_HY-EA/submission_4"   # NOTE: project folder (Data/, Analysis/) used by all Step scripts
fpath_WB <- "path/to/WB_atlas/Common/"   # NOTE: AIT21 whole-mouse-brain files: cl.clean.rda, anno.df.v9.parquet, atlas_brain_638850.meta.rda
fpath_CV <- "path/to/other_scripts/"   # NOTE: not used by the Step scripts
fpath_R <- "path/to/Source_file"; fpath_bigcat <- "path/to/HY-EA/third_party/scrattch.bigcat"; fpath_HANN <- "path/to/HY-EA/third_party/scrattch.mapping/Step_1"   # NOTE: folder with the R helpers sourced by Step_1 and Step_4 (see README); fpath_bigcat and fpath_HANN (added for the deposit): the GPL-3 helpers in third_party/

library(googlesheets4)
tmp=googlesheets4::gs4_deauth()
ssw <- "path/to/AIT21_taxonomy_sheet"   # NOTE: Google Sheet (URL or ID) with sheets cl.df.v9_230722, subclass.v9, supertype.v9; for a local .xlsx copy use readxl::read_excel(), as R/Fig_pre_DW.R does
cl.df <- read_sheet(ssw, sheet="cl.df.v9_230722")
cl.df$cl <- as.character(as.integer(cl.df$cl))
cl.df <- cl.df[cl.df$class_label != "LQ",]
cl.df$size = cl.df$v2.size + cl.df$v3.size
sc.df.v9 <- read_sheet(ssw, sheet="subclass.v9")
st.df.v9 <- read_sheet(ssw, sheet="supertype.v9")

ssr <- "path/to/AIT21_colorpal_sheet"   # NOTE: Google Sheet (URL or ID) with sheets Region, nt_type, classes, subclasses, supertypes, clusters
broad_region <- read_sheet(ssr, sheet="Region")
nt_types <- read_sheet(ssr, sheet="nt_type")
class.df <- read_sheet(ssr, sheet="classes")
sclass.df <- read_sheet(ssr, sheet="subclasses")
sup.df <- read_sheet(ssr, sheet="supertypes")
clus.df <- read_sheet(ssr, sheet="clusters")

## add supertype info to clus.df
clus.df$supertype_id <- cl.df$supertype_id[match(clus.df$cl, cl.df$cl)]
clus.df <- clus.df %>% left_join(sup.df)
sup.df <- sup.df[sup.df$supertype_id %in% clus.df$supertype_id,]

select.class.HY_EA <- c(11:16); select.class.NN <- as.numeric(c(30:34)) 
class.df.HY_EA <- class.df %>% filter(class_id %in% select.class.HY_EA)
  
cl.df.HY_EA <- cl.df %>% filter(class_id %in% select.class.HY_EA)
select.sc.HY_EA <- unique(cl.df.HY_EA$subclass_id)
select.st.HY_EA <- unique(cl.df.HY_EA$supertype_id)
select.cl.HY_EA <- unique(cl.df.HY_EA$cluster_id)
sc.df.HY_EA <- sclass.df %>% filter(subclass_id %in% select.sc.HY_EA)
st.df.HY_EA <- sup.df %>% filter(supertype_id %in% select.st.HY_EA)

select.cl.HY_EA.sex <- cl.df.HY_EA %>% 
  filter(sex.bias %in% c("sex-dominant","sex-specific")) %>% pull(cluster_id)
prop.M <- cl.df.HY_EA %>% 
  filter(cluster_id %in% select.cl.HY_EA.sex) %>% pull(M)
prop.F <- cl.df.HY_EA %>% 
  filter(cluster_id %in% select.cl.HY_EA.sex) %>% pull(F)
select.cl.HY_EA.M <- select.cl.HY_EA.sex[prop.M>prop.F]
select.cl.HY_EA.F <- select.cl.HY_EA.sex[prop.M<prop.F]

select.class <- c(13:16)
cl.df.select <- cl.df %>% filter(class_id %in% select.class)
select.sc <- unique(cl.df.select$subclass_id)
select.st <- unique(cl.df.select$supertype_id)
select.cl <- unique(cl.df.select$cluster_id)

pre_mfish <- c("ref_M","ref_F","ref_ccf","beh_M")
Behav.levels <- c("Control_M","Attack_M","Sexual_M","Control_F","Sexual_F","Control_Fear","Fear_strong",
                  "Control_Feeding","Fasting","Re-fed_0.5","Control_Mother","Maternal_Aggression")
roi.levels <- c("Mouse Multiome HY-PAL - MEZ-PVZ-PVR-BST ant","Mouse Multiome HY-PAL - MEZ-PVZ-PVR-BST post",
                "Mouse Multiome HY-STR - MEZ-PVZ-PVR-CEA-MEA ant","Mouse Multiome HY-STR - MEZ-PVZ-PVR-CEA-MEA post")
roi_d.levels <- c("ROI-1","ROI-2","ROI-3","ROI-4")
type.levels <- c("HANN","knn","rf")

IEGs.Kim <- as.matrix(read.table("path/to/IEG_set/IEGs_Kim.txt", sep = "\t"))   # NOTE: IEG lists, one gene symbol per line (see README)
IEGs.Tyssowski_1 <- as.matrix(read.table("path/to/IEG_set/Tyssowski_1.txt", sep = "\t"))
IEGs.Tyssowski_2 <- as.matrix(read.table("path/to/IEG_set/Tyssowski_2.txt", sep = "\t"))
IEGs.Hrvatin_1 <- as.matrix(read.table("path/to/IEG_set/Hrvatin_1_v2.txt", sep = "\t"))
IEGs.Hrvatin_2 <- as.matrix(read.table("path/to/IEG_set/Hrvatin_2_v2.txt", sep = "\t"))

genes.sex <- as.matrix(c("Ddx3y", "Eif2s3y", "Uty", "Kdm5d", "Gm29650", "Xist", "Tsix"))
genes.IEGs <- union(union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),IEGs.Kim)
load("path/to/rm.genes.rda")   # NOTE: provides rm.genes (the same file as Step_1 line 112)
rm.genes.new <- c("Atp5mpl"); genes.qc = union(rm.genes,rm.genes.new)

fname_mfish <- c("ref/mouse_609882_filtered.h5ad","ref/mouse_609889_filtered.h5ad",
                 "ref/mouse_638850_processed_SIS.h5ad",
                 "behavior/whole_dataset/whole_ad.h5ad")
pre_mfish <- c("ref_M","ref_F","ref_ccf","beh_M")

#load AIT21
load(file.path(fpath_WB,'cl.clean.rda'))
anno.df.all = open_dataset(file.path(fpath_WB,"anno.df.v9.parquet" ))
anno.df.all = anno.df.all %>% collect()
rownames(anno.df.all)<- anno.df.all$sample_id
anno.df.all = anno.df.all[, c("cl", setdiff(colnames(anno.df.all), colnames(cl.df)))]
anno.df.all = anno.df.all %>% left_join(cl.df)

############################################################################################################   [NOTE: the session setup ends at line 105. The lines below need outputs of Step_2 and Step_4, load the MERFISH tables and compute summary numbers.]
#load Behavior + Multiome
dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_scVI.HY_EA_",fname_post,".rda"))

sc.df.act <- read.csv(paste0(fpath_out_new,"/Data/csv/cell_type_info/",fname_post,"/sc.df.act_rf.csv"), header = TRUE)
st.df.act <- read.csv(paste0(fpath_out_new,"/Data/csv/cell_type_info/",fname_post,"/st.df.act_rf.csv"), header = TRUE)
# cl.df.act <- read.csv(paste0(fpath_out_new,"/Data/csv/cell_type_info/",fname_post,"/cl.df.act_rf.csv"), header = TRUE)
sc.df.act$X <- NULL; st.df.act$X <- NULL; # cl.df.act$X <- NULL

### load merfish data
load(file.path(fpath_WB,"atlas_brain_638850.meta.rda"))

load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[1],".anno.rda"))
merfish.anno.M <- merfish.anno %>% filter(final_filter %in% "FALSE")
load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[2],".anno.rda"))
merfish.anno.F <- merfish.anno %>% filter(final_filter %in% "FALSE")

load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[3],".anno.ccf.rda"))
merfish.anno.ccf <- merfish.anno.ccf %>% filter(final_filter %in% "FALSE")
length(which(is.na(merfish.anno.ccf$structure_id) == T))

####################################################################################
### add CCF
ccf_anno <- read.csv(file.path(fpath_out,"Data/csv/adult_mouse_brain_ccfv3.csv"), header = TRUE)
colnames(ccf_anno)[1] <- "structure_id"
ccf_anno$structure_id <- as.integer(ccf_anno$structure_id)

setnames(merfish.anno.ccf,
         c("CDM_class_name","CDM_subclass_name","CDM_supertype_name","CDM_cluster_name","ccf_x","ccf_y","ccf_z"),
         c("class_id_label","subclass_id_label","supertype_id_label","cluster_id_label","CCF_bin_x","CCF_bin_y","CCF_bin_z"))

merfish.anno.ccf$structure_id <- as.integer(as.character(merfish.anno.ccf$structure_id))
# merfish.anno.ccf$global_y = -merfish.anno.ccf$global_y

MOI <- c("class_id_label","subclass_id_label","supertype_id_label","cluster_id_label",
         "center_x","center_y","center_z","global_x","global_y","global_z","CCF_bin_x","CCF_bin_y","CCF_bin_z",
         "section","structure_id","structure_acronym")

merfish.anno <- merfish.anno.ccf[,MOI]
merfish.anno <- merfish.anno %>% 
  left_join(select(ccf_anno, structure_id, graph_order, CCF_level1,CCF_level2,CCF_level3, CCF_level4,layer, plot_level1, plot_level2, plot_fig_level1, plot_fig_level2,CCF_CNU_HYa ),
            by = "structure_id")

merfish.anno$cell_id = rownames(merfish.anno)
colnames(merfish.anno) <- gsub("3D", "", colnames(merfish.anno))

merfish.anno <- merfish.anno %>% left_join(class.df[,c("class_id_label", "class_id")]) %>%
  left_join(sclass.df[,c("subclass_id_label", "subclass_id")]) %>% 
  left_join(sup.df[,c("supertype_id_label", "supertype_id")]) %>% 
  left_join(clus.df[,c("cluster_label", "cluster_id")], by=c("cluster_id_label"="cluster_label"))

#########################################################################################################
#venn diagram (IEGs)
# devtools::install_github("gaospecial/ggVennDiagram", lib = "path/to/R/4.3")
library(ggVennDiagram)
list.genes <- list("rPRG_Tyssowski" = IEGs.Tyssowski_1, "dPRG_Tyssowski" = IEGs.Tyssowski_2, 
                   "rPRG_Hrvatin" = IEGs.Hrvatin_1, "IEG_Kim" = IEGs.Kim)
pdf_fname <- "Fig_S12/venn_diagram_IEG_sets.pdf"

ggVennDiagram(list.genes, label_alpha = 0, edge_size = 0.2) +
  ggplot2::scale_fill_gradient(low="white",high = "red")
pdf(file.path(fpath_out,pdf_fname),height=4,width=5)
dev.off()
  
#########################################################################################################
m<-3
sc.df <- read.csv(file.path(fpath_out,"Data/csv/cell_type_info/sc.df.act_HANN.csv"), header = TRUE)
# st.df <- read.csv(paste0(fpath_out,"/Data/csv/cell_type_info/st.df.act_",type.levels[m],".csv"), header = TRUE)
st.df <- read.csv(paste0(fpath_out,"/Data/csv/cell_type_info/st.df.act_",type.levels[m],"_adj.csv"), header = TRUE)

sdx_beh = match(Neuron_F.HY_EA$Exp_condition_F,Behav.levels)
sdx_roi_d = match(Neuron_F.HY_EA$roi_d,roi_d.levels)
num_rep = matrix(0,nrow = length(Behav.levels), ncol = 1)
num_lib = matrix(0,nrow = length(Behav.levels)+1, ncol = length(roi_d.levels)+1)
num_cell = matrix(0,nrow = length(Behav.levels)+1, ncol = length(roi_d.levels)+1)
for (i in 1:length(Behav.levels)) {
  ind_beh = which(sdx_beh == i)
  tmp_meta = Neuron_F.HY_EA@meta.data[ind_beh,]
  num_rep[i] = length(unique(tmp_meta$external_donor_name))
  num_lib[i,5] = length(unique(tmp_meta$load_name))
  num_cell[i,5] = length(ind_beh)
  for (j in 1:length(roi_d.levels)) {
    ind_cell = intersect(ind_beh,which(sdx_roi_d == j))
    tmp_meta = Neuron_F.HY_EA@meta.data[ind_cell,]
    num_lib[i,j] = length(unique(tmp_meta$load_name))
    num_cell[i,j] = length(ind_cell)
  }
}
num_lib[length(Behav.levels)+1,] = colSums(num_lib)
num_cell[length(Behav.levels)+1,] = colSums(num_cell)
View(num_rep)
View(num_lib)
View(num_cell)

#########################################################################################################
anno.df.HY_EA <- anno.df.all %>% filter(class_id %in% select.class.HY_EA)
nrow(anno.df.HY_EA)
median(anno.df.HY_EA$gene.counts.0); std(anno.df.all$gene.counts.0)
median(anno.df.HY_EA$umi.counts); std(anno.df.all$umi.counts)

anno.df.v2 <- anno.df.all %>% filter(class_id %in% select.class.HY_EA) %>%
  filter(method %in% "10Xv2")
anno.df.v3 <- anno.df.all %>% filter(class_id %in% select.class.HY_EA) %>%
  filter(method %in% "10Xv3")

nrow(anno.df.v2)
median(anno.df.v2$gene.counts.0); std(anno.df.v2$gene.counts.0)
median(anno.df.v2$umi.counts); std(anno.df.v2$umi.counts)

nrow(anno.df.v3)
median(anno.df.v3$gene.counts.0); std(anno.df.v3$gene.counts.0)
median(anno.df.v3$umi.counts); std(anno.df.v3$umi.counts)

##########################################################################################
load("path/to/ARC_LIMS_HEAD_Network_MTX-2163_mouse/ARC_LIMS_HEAD_Network_PAL_MTX-12023_RNAonly_samp.dat_240105.rda")   # NOTE: sample tables in the count-matrix folders of Step_1 (lines 2-8)
samp.dat_1 <- samp.dat
load("path/to/ARC_LIMS_HEAD_Network_MTX-2163_mouse/ARC_LIMS_HEAD_Network_STR_RNAonly_samp.dat_240108.rda")
samp.dat_2 <- samp.dat
load("path/to/ARC_LIMS_RTX_Supplement_mouse/HEAD/ARC_LIMS_RTX_HEADsup_PAL_RNAonly_samp.dat_231012.rda")
samp.dat_3 <- samp.dat
load("path/to/ARC_LIMS_RTX_Supplement_mouse/HEAD/ARC_LIMS_RTX_HEADsup_STR_RNAonly_samp.dat_231012.rda")
samp.dat_4 <- samp.dat

load_name_all <- unique(Neuron_F.HY_EA$load_name)
samp.dat_1 <- samp.dat_1 %>% filter(load_name %in% load_name_all)
samp.dat_2 <- samp.dat_2 %>% filter(load_name %in% load_name_all)
samp.dat_3 <- samp.dat_3 %>% filter(load_name %in% load_name_all)
samp.dat_4 <- samp.dat_4 %>% filter(load_name %in% load_name_all)

MOI <- c("GEX_Mean_raw_reads_per_cell","ATAC_Mean_raw_read_pairs_per_cell")
samp.dat <- rbind(samp.dat_1[,MOI],samp.dat_2[,MOI],samp.dat_3[,MOI],samp.dat_4[,MOI])

median(samp.dat$GEX_Mean_raw_reads_per_cell); std(samp.dat$GEX_Mean_raw_reads_per_cell)
median(samp.dat$ATAC_Mean_raw_read_pairs_per_cell); std(samp.dat$ATAC_Mean_raw_read_pairs_per_cell)
