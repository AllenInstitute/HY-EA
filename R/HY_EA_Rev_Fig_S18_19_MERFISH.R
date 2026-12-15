# HY_EA_Rev_Fig_S18_19_MERFISH.R  (original file name: HY_EA_Rev_Fig_S18_19_MERFISH_v9_short.R)
#
# Behavior MERFISH: cell QC, normalization, RF/kNN filtering of the transferred supertype labels,
# the rf-filtered supertype list, and the Fos Wilcoxon tests (Methods, "Differential expression
# analysis of Fos during male social behavior (MERFISH)"; ED Fig. 16c-d, Suppl. Fig. 6,
# Python/cross_modal_enrichment.py). It is the full version of the DE part of R/HY_EA_Rev_Fig_S19.R.
# Run after Step_0_Initialization.R (fpath_out, fpath_bigcat, pre_mfish, Behav.levels, st.df.v9,
# cl.df.clean) and after map_Ref_onto_Query_RF_MERFISH.R / run_cal_knn_avg_zscore_MERFISH.R.
# Also needs library(Seurat) (v5.0.3), scrattch.hicat (sample_cells), dplyr, and fpath_anal
# (analysis output folder; not set in Step_0).
# Inputs : whole_ad.h5ad (behavior MERFISH), csv/MERFISH_behavior_sample_info.csv,
#          csv/hyea_qc_tracker.csv, the scVI run folder AIT21_Mfish_491 (adata.h5ad, mapping_RF/,
#          knn_avg_zscore/).
# Outputs: Data/MERFISH/beh_M.{anno,data,anno.qc,data.count,data.norm}.rda;
#          Data/csv/cell_type_info/AIT21_Mfish.MERFISH_supertype_rf_filtered_.csv (supertypes with
#          >= 50 cells and >= 2 replicates in each of the 3 conditions);
#          csv/DE/MERFISH/AIT21_Mfish.MERFISH_supertype_wilcox_rf_filtered__sub/<supertype>_<i>_<j>.csv
#          (FindMarkers; 1_2 = Attack_M vs Control_M, 1_3 = Sexual_M vs Control_M, 2_3 not used).
#          cross_modal_enrichment.py and the S19 MATLAB script read these under slightly different
#          names (..._rf_filtered.csv, ..._wilcox_rf_filtered_sub): rename or edit the paths.
#
# NOTE (Methods): normalization is counts / cell volume x 1e4, then / total counts of the section
#   x 1e7 (two lines below "scale.factor"); the Methods mention only cell volume.
# NOTE (Methods): avg_log2FC is Seurat's FindMarkers fold change on the subsampled cells. Seurat
#   v5.0.3 applies expm1() (natural-log inverse) to the "data" layer before averaging, but the layer
#   here holds log2(norm + 1), so avg_log2FC is not log2 of the ratio of mean normalized expression:
#   it is shrunk toward 0 at low expression (pseudocount 1) and inflated at high expression (e.g. a
#   true 2-fold change at mean 10 vs 20 gives 1.35, at 2 vs 4 gives 1.06; constant-value example,
#   real cell-to-cell spread changes the numbers). The Methods say log2(FC) "was
#   computed from the mean normalized expression of all cells in each condition".
#   Decided 2026-12-15: keep the results; the Methods are reworded to describe this value.
# NOTE: the RF and kNN files are read with no pfix ("...rfprob.rda",
#   "...knn_avg_zscore.supertype_ref.centroid.rda"). The final RF is the flat nsub_3000 run, written as
#   ...rfprob_nsub_3000.rda and ...supertype_nsub_3000_ref.centroid.rda: copy them to the names
#   read here. (Setting pfix = "_nsub_3000" would also find them, but pfix is part of the
#   rf-filtered csv and DE folder names too, which would then change.) For the paper the two
#   files were renamed to the names read here by hand.
# NOTE: the cell filter uses raw.zscore (not kNN-smoothed); Methods describe the smoothed z-score.
#
# Changes from the version used for the paper: library-path comments removed; conda environment by
# name; plotting helpers sourced from fpath_bigcat (third_party/scrattch.bigcat). Code otherwise unchanged.

library(ggfun)
library(matrixStats)
library(hrbrthemes)
library(viridis)

library(ggraph)
library(igraph)
#theme_set(theme_void())
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)

library(paletteer)

library(reticulate)
library(anndata)
use_condaenv('cirro38')   # envs/cirro38.yml

setwd(paste0(fpath_out,"/Fig_S18_19"))
beh.info = read.csv("csv/MERFISH_behavior_sample_info.csv", header = TRUE)
exp.info = read.csv("csv/hyea_qc_tracker.csv", header = TRUE, colClasses = "character")

addSmallLegend <- function(myPlot, pointSize = 0.75, textSize = 6, spaceLegend = 0.5, ncol=1) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize)),
           fill=guide_legend(ncol=ncol)) +
    theme(legend.title = element_text(size = textSize), 
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

#=======================================
# MERFISH plotting per ROI
#=======================================
source(file.path(fpath_bigcat, "merfish_plot.R"))   # third_party/scrattch.bigcat (fpath_bigcat, Step_0)
source(file.path(fpath_bigcat, "reduceDimension_plot.R"))
source(file.path(fpath_bigcat, "merfish_plot_outline.R"))

####################################################################################
# load the data (at first)
ann = read_h5ad(file.path(fpath_out,"Data/MERFISH/behavior/whole_dataset/whole_ad.h5ad"))
merfish.anno = ann$obs
merfish.anno$cell_id = ann$obs_names
rownames(merfish.anno) = merfish.anno$cell_id
# merfish.anno$cell_id = paste0(pre_mfish[4],":",merfish.anno$id)
# table(merfish.anno$dataset_id)

merfish.anno$spatial_rotate_x = ann$obsm$spatial_rotate[,1]
merfish.anno$spatial_rotate_y = ann$obsm$spatial_rotate[,2]

sdx_id = match(merfish.anno$dataset_id,beh.info$animal_id)
merfish.anno$Exp_con <- beh.info$Behavior[sdx_id]
merfish.anno$Exp_con_d <- beh.info$sample_id[sdx_id]
merfish.anno$Rep <- beh.info$Rep[sdx_id]

sdx = match(merfish.anno$section,exp.info$experiment_id)
merfish.anno$species = merfish.anno$specimen
merfish.anno$specimen = exp.info$specimen[sdx]

merfish.data = ann$X
save(merfish.anno, file=paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".anno.rda"))
save(merfish.data, file=paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".data.rda"))

merfish.anno.qc = merfish.anno %>% filter(final_qc_passed %in% "TRUE")
merfish.anno.qc = merfish.anno.qc %>% filter((volume > 100) & (volume < 3000))
merfish.anno.qc = merfish.anno.qc %>% filter((total_counts_no_blanks > 50) & (total_counts_no_blanks < 3000))
merfish.anno.qc = merfish.anno.qc %>% filter(n_genes_by_counts_no_blanks > 15)

merfish.data.count <- merfish.data[merfish.anno.qc$cell_id,]

total.count.section = merfish.anno.qc %>% group_by(section) %>% 
  summarize(n=sum(total_counts_no_blanks))
sdx = match(merfish.anno.qc$section,total.count.section$section) #which(is.na(sdx))
merfish.anno.qc$total.count.section = total.count.section$n[sdx]

scale.factor = c(10000,10000000)
merfish.data.norm <- merfish.data.count/merfish.anno.qc$volume*scale.factor[1]
merfish.data.norm <- merfish.data.norm/merfish.anno.qc$total.count.section*scale.factor[2]

save(merfish.anno.qc, file=paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".anno.qc.rda"))
save(merfish.data.count, file=paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".data.count.rda"))
save(merfish.data.norm, file=paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".data.norm.rda"))
rm(ann)

##########################################################################################
# DE Analysis (pre) - rf
load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".anno.rda"))
load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".data.rda"))
load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".anno.qc.rda"))
load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".data.count.rda"))
load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".data.norm.rda"))
# load(paste0(fpath_out,"/Data/MERFISH/",pre_mfish[4],".data.norm_F.rda"))

ind_scVI = 3

genes.all = colnames(merfish.data.count)
genes.no_blanks = genes.all[!stringr::str_detect(genes.all,fixed("Blank-"))]
genes.blanks = genes.all[stringr::str_detect(genes.all,fixed("Blank-"))]

scVI_dir = file.path(fpath_out, "Data/scVI")
fname.scVI = c("AIT21_Mfish_385","AIT21_Mul_Mfish_385","AIT21_Mfish_491","AIT21_Mul_Mfish_491")
IN_dir = file.path(scVI_dir,fname.scVI[ind_scVI])
str_scVI = unlist(strsplit(fname.scVI[ind_scVI],"_491"))

ann = read_h5ad(file.path(IN_dir,"adata.h5ad"))
anno.df = ann$obs
ref.sample_id = rownames(anno.df[anno.df$tech %in% c("sc10Xv2","sc10Xv3"),]) 
MERFISH.sample_id = rownames(anno.df[anno.df$tech == "MERFISH",]) 
if (ind_scVI %in% grep("Mul",fname.scVI)) {
  Multiome.sample_id = rownames(anno.df[anno.df$tech == "Multiome",])
}
rm(ann)

querystr = "MERFISH"
anno.df = merfish.anno.qc %>% filter(cell_id %in% MERFISH.sample_id)
# temp.counts = t(merfish.data.count[MERFISH.sample_id,genes.no_blanks])
temp.counts = t(merfish.data.norm[MERFISH.sample_id,genes.no_blanks])
# temp.counts = t(merfish.data.norm_F[MERFISH.sample_id,genes.no_blanks])

cl.res = "supertype"
thr_nCell = 50
nsub = 1000
pfix = ""

selected_label = paste0(cl.res,"_id_label")
COI <- Behav.levels[1:3]
COI.fname <- stringr::str_replace(COI, "_", "-")
ind_Exp_con <- matrix(0,nrow=3,ncol=2)
ind_Exp_con[,1] <- c(1,1,2)
ind_Exp_con[,2] <- c(2,3,3)

######################
# for the case of RF-label transfer
######################
fname_rf = paste0("mapping_RF/AIT21_",querystr,"_",selected_label,".rfprob",pfix,".rda")
fname_full = file.path(IN_dir,fname_rf)  
load(fname_full)
sdx = match(anno.df$cell_id,y$sample_id)
anno.df$rf_prob = y$prob[sdx]
anno.df$label_pred = y$pred[sdx]

load(paste0(IN_dir,"/knn_avg_zscore/",str_scVI,".",querystr,".knn_avg_zscore.",cl.res,pfix,"_ref.centroid.rda"))
sdx = match(anno.df$cell_id,knn_avg_zscore_cor$sample_id)
anno.df$knn.dist = knn_avg_zscore_cor$raw.dist[sdx]
anno.df$knn.zscore = knn_avg_zscore_cor$raw.zscore[sdx]
anno.df$knn.avg_zscore = knn_avg_zscore_cor$avg.zscore[sdx]

data.use = "rf_filtered"
anno.df_F = anno.df %>% filter((rf_prob > 0.35) & (knn.zscore < 1.25))
label_pred_n = anno.df_F %>% group_by(label_pred) %>% summarise(n=n()) %>% pull(n)

######################
# filter subclass/supertype/cluster (w/ Rep)
######################
if (cl.res == "supertype") {
  anno.df_F <- anno.df_F %>% 
    left_join(select(st.df.v9, supertype_id_label, subclass_id_label), by=c("label_pred"="supertype_id_label")) 
} else if (cl.res == "cluster") {
  anno.df_F <- anno.df_F %>% 
    left_join(select(cl.df.clean, cluster_id_label, supertype_id_label, subclass_id_label), by=c("label_pred"="cluster_id_label")) 
}

cl_id_label_all = sort(unique(anno.df_F$label_pred))
ind.cl = matrix(0, nrow = length(cl_id_label_all), ncol = length(COI))
rownames(ind.cl) <- cl_id_label_all
colnames(ind.cl) <- COI
bad_cl <- list()
for (k in 1:length(COI)) {
  temp.meta = anno.df_F %>% filter(Exp_con %in% COI[k])
  COI.cl = row.names(table(temp.meta$label_pred))
  freq_cl = table(temp.meta$label_pred)
  sdx_cl <- match(COI.cl,cl_id_label_all) #which(is.na(sdx_cl))
  bad_cl_1 <- row.names(freq_cl[freq_cl < thr_nCell])
  temp.cl <- temp.meta %>% group_by(label_pred) %>%
    mutate(num_rep_cl = length(unique(Rep))) %>%
    filter(num_rep_cl < 2)
  bad_cl_2 = unique(temp.cl$label_pred)
  bad_cl[[k]] = union(bad_cl_1,bad_cl_2)
}
cl_id_label = sort(setdiff(cl_id_label_all,unique(unlist(bad_cl))))
write.csv(cl_id_label, file = paste0(fpath_out,"/Data/csv/cell_type_info/",str_scVI,".",querystr,"_",cl.res,"_",data.use,"_",pfix,".csv"))

####################################################################################
# DE - FindMarkers 
# library(MAST)
# test.use <- c("MAST")
# latent.var <- c("Rep")
test.use <- c("wilcox")
latent.var <- NULL

tmp = read.csv(paste0(fpath_out,"/Data/csv/cell_type_info/",str_scVI,".",querystr,"_",cl.res,"_",data.use,"_",pfix,".csv"), 
               header = TRUE)
# fpath_DE <- paste0(fpath_anal,"/csv/DE/MERFISH/",str_scVI,".",querystr,"_",cl.res,"_",test.use,"_",data.use,"_",pfix,"/")
fpath_DE <- paste0(fpath_anal,"/csv/DE/MERFISH/",str_scVI,".",querystr,"_",cl.res,"_",test.use,"_",data.use,"_",pfix,"_sub/")

temp.clusters = tmp[,2]
temp.fname <- stringr::str_replace_all(temp.clusters, "/", "-")
ident.Exp_con <- c("Exp_con")

if(!file.exists(fpath_DE)) dir.create(fpath_DE)

rf.cl = as.matrix(anno.df_F$label_pred)
names(rf.cl) = anno.df_F$cell_id
sub_sample = sample_cells(rf.cl, nsub, seed=1)
# sub_sample = anno.df_F$cell_id

sdx = match(sub_sample,anno.df_F$cell_id) 
anno.df_F_sub = anno.df_F[sdx,]

for (k in 1:length(temp.clusters)) {
  temp.anno = anno.df_F %>% filter(label_pred %in% temp.clusters[k])
  
  sample_id <- temp.anno$cell_id
  temp.data.k <- CreateSeuratObject(counts = t(merfish.data.count[sample_id,genes.no_blanks]), meta.data = temp.anno)  
  norm.data <- t(merfish.data.norm[sample_id,genes.no_blanks])
  norm.data <- as(norm.data, "CsparseMatrix")
  temp.data.k[["RNA"]]$counts_norm <- norm.data
  norm.data <- log2(norm.data+1)
  temp.data.k[["RNA"]]$data <- norm.data
  
  # temp.data <- temp.data.k
  temp.data <- subset(temp.data.k, cells = intersect(sample_id,sub_sample))
  
  Idents(temp.data) <- ident.Exp_con
  if (length(row.names(table(temp.data@active.ident))) == 3) {
    for (m in 1:nrow(ind_Exp_con)) {
      DE <- FindMarkers(temp.data, ident.1 = COI[ind_Exp_con[m,2]], ident.2 = COI[ind_Exp_con[m,1]],
                        min.pct=0, test.use = test.use, latent.var = latent.var)  

      write.csv(DE, file = paste0(fpath_DE,temp.fname[k],"_",ind_Exp_con[m,1],"_",ind_Exp_con[m,2],".csv"))
    }   
  }
}


