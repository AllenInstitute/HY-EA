# Fig_pre_DW.R
# Setup / preprocessing. Defines data paths, loads packages, the reference HY-EA objects and gene lists. Run this FIRST; later scripts reuse its objects.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular, anatomical, and functional organization of neuronal
# types in the hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

# .libPaths(...)   # NOTE: set your R library path(s) here if needed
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
options(stringsAsFactors = FALSE)

library(readxl)
ssw <- "path/to/WB_taxonomy_HY-EA.xlsx"   
ssr <- "path/to/WB_colorpal_HY-EA.xlsx"   

cl.df <- read_excel(ssw, sheet = "cl.df.v9_230722")
cl.df$cl <- as.character(as.integer(cl.df$cl))
cl.df <- cl.df[cl.df$class_label != "LQ", ]
cl.df$size <- cl.df$v2.size + cl.df$v3.size
sc.df.v9 <- read_excel(ssw, sheet = "subclass.v9")
st.df.v9 <- read_excel(ssw, sheet = "supertype.v9")

broad_region <- read_excel(ssr, sheet = "Region")
nt_types <- read_excel(ssr, sheet = "nt_type")
class.df <- read_excel(ssr, sheet = "classes")
sclass.df <- read_excel(ssr, sheet = "subclasses")
sup.df <- read_excel(ssr, sheet = "supertypes")
clus.df <- read_excel(ssr, sheet = "clusters")

## add supertype info to clus.df
clus.df$supertype_id <- cl.df$supertype_id[match(clus.df$cl, cl.df$cl)]
clus.df <- clus.df %>% left_join(sup.df)
sup.df <- sup.df[sup.df$supertype_id %in% clus.df$supertype_id,]

select.class.HY_EA <- c(11:16)
class.df.HY_EA <- class.df %>% filter(class_id %in% select.class.HY_EA)
  
cl.df.HY_EA <- cl.df %>% filter(class_id %in% select.class.HY_EA)
select.sc.HY_EA <- unique(cl.df.HY_EA$subclass_id)
select.st.HY_EA <- unique(cl.df.HY_EA$supertype_id)
select.cl.HY_EA <- unique(cl.df.HY_EA$cluster_id)
sc.df.HY_EA <- sclass.df %>% filter(subclass_id %in% select.sc.HY_EA)
st.df.HY_EA <- sup.df %>% filter(supertype_id %in% select.st.HY_EA)

sc.df.act <- read.csv("path/to/sc.df.act_rf.csv", header = TRUE)
st.df.act <- read.csv("path/to/st.df.act_rf_v2.csv", header = TRUE)
cl.df.act <- read.csv("path/to/cl.df.act_rf.csv", header = TRUE)
sc.df.act$X <- NULL
st.df.act$X <- NULL
cl.df.act$X <- NULL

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
roi_d.levels <- c("ROI-1","ROI-2","ROI-3","ROI-4")
type.levels <- c("HANN","knn","rf")

IEGs.Kim <- as.matrix(read.table("path/to/IEGs_Kim.txt", sep = "\t")) 
IEGs.Tyssowski_1 <- as.matrix(read.table("path/to/Tyssowski_1.txt", sep = "\t"))
IEGs.Tyssowski_2 <- as.matrix(read.table("path/to/Tyssowski_2.txt", sep = "\t")) 
IEGs.Hrvatin_1 <- as.matrix(read.table("path/to/Hrvatin_1_v2.txt", sep = "\t"))
IEGs.Hrvatin_2 <- as.matrix(read.table("path/to/Hrvatin_2_v2.txt", sep = "\t"))

genes.sex <- as.matrix(c("Ddx3y", "Eif2s3y", "Uty", "Kdm5d", "Gm29650", "Xist", "Tsix"))
genes.IEGs <- union(union(IEGs.Tyssowski_1,IEGs.Hrvatin_1),IEGs.Kim)
load("path/to/rm.genes.rda")
rm.genes.new <- c("Atp5mpl"); genes.qc = union(rm.genes,rm.genes.new)

fname_mfish <- c("ref/mouse_609882_filtered.h5ad","ref/mouse_609889_filtered.h5ad",
                 "ref/mouse_638850_processed_SIS.h5ad",
                 "behavior/whole_dataset/whole_ad.h5ad")
pre_mfish <- c("ref_M","ref_F","ref_ccf","beh_M")

#load ABC reference atlas
load("path/to/cl.clean.rda")
anno.df.all = open_dataset("path/to/anno.df.v9.parquet")
anno.df.all = anno.df.all %>% collect()
rownames(anno.df.all)<- anno.df.all$sample_id
anno.df.all = anno.df.all[, c("cl", setdiff(colnames(anno.df.all), colnames(cl.df)))]
anno.df.all = anno.df.all %>% left_join(cl.df)

#load Behavior + Multiome
load("path/to/Neuron_F.HY_EA_AIT21_new.rda")

### load merfish data
load("path/to/atlas_brain_638850.meta.rda")
load("path/to/mouse_609882_filtered.h5ad")
merfish.anno.M <- merfish.anno %>% filter(final_filter %in% "FALSE")
load("path/to/mouse_609889_filtered.h5ad")
merfish.anno.F <- merfish.anno %>% filter(final_filter %in% "FALSE")

load("path/to/mouse_638850_processed_SIS.h5ad")
merfish.anno.ccf <- merfish.anno.ccf %>% filter(final_filter %in% "FALSE")
length(which(is.na(merfish.anno.ccf$structure_id) == T))

####################################################################################
### add CCF
ccf_anno <- read.csv("path/to/adult_mouse_brain_ccfv3.csv", header = TRUE)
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

