# HY_EA_Rev_Fig_S18.R
# Extended Data Fig. 15b-c: behavior MERFISH QC, subclass composition along the anterior-posterior axis, and violin plots.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(ggfun)
library(matrixStats)
library(hrbrthemes)
library(viridis)

library(ggraph)
library(igraph)
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)
library(paletteer)

library(reticulate)
library(anndata)
# use_condaenv("<your-conda-env>")   # NOTE: set your own reticulate conda env

beh.info = read.csv("MERFISH_behavior_sample_info.csv", header = TRUE)
exp.info = read.csv("hyea_qc_tracker.csv", header = TRUE, colClasses = "character")

##########################################################################################
# Load Behavior + MERFISH data
load(paste0("path/to/",pre_mfish[4],".anno.rda"))
load(paste0("path/to/",pre_mfish[4],".data.rda"))
load(paste0("path/to/",pre_mfish[4],".anno.qc.rda"))
load(paste0("path/to/",pre_mfish[4],".data.count.rda"))
load(paste0("path/to/",pre_mfish[4],".data.norm.rda"))

ind_scVI = 3

genes.all = colnames(merfish.data.count)
genes.no_blanks = genes.all[!stringr::str_detect(genes.all,fixed("Blank-"))]
genes.blanks = genes.all[stringr::str_detect(genes.all,fixed("Blank-"))]

fname.scVI = c("AIT21_Mfish_385","AIT21_Mul_Mfish_385","AIT21_Mfish_491","AIT21_Mul_Mfish_491")
str_scVI = unlist(strsplit(fname.scVI[ind_scVI],"_491"))

ann = read_h5ad("path/to/adata.h5ad")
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

# cl.res = "supertype"
# thr_nCell = 50
# nsub = 1000
cl.res = "subclass"
thr_nCell = 100
nsub = 5000

selected_label = paste0(cl.res,"_id_label")

fname_rf = paste0("path/to/AIT21_",querystr,"_",selected_label,".rfprob.rda"); load(fname_rf)   # NOTE: fname_rf was not defined in this script; named as in S19.R (pfix ""). The deposited MERFISH RF and kNN runs are at supertype level (cl.res = "supertype")
anno.df$rf_prob = y$prob
anno.df$rf_pred = y$pred

load(paste0("path/to/",str_scVI,".",querystr,".knn_avg_zscore.",cl.res,"_ref.centroid.rda"))
sdx = match(anno.df$cell_id,knn_avg_zscore_cor$sample_id)
anno.df$knn.dist = knn_avg_zscore_cor$raw.dist[sdx]
anno.df$knn.zscore = knn_avg_zscore_cor$raw.zscore[sdx]
anno.df$knn.avg_zscore = knn_avg_zscore_cor$avg.zscore[sdx]

COI <- Behav.levels[1:3]
COI.fname <- stringr::str_replace(COI, "_", "-")
ind_Exp_con <- matrix(0,nrow=3,ncol=2)
ind_Exp_con[,1] <- c(1,1,2)
ind_Exp_con[,2] <- c(2,3,3)

filter.use = "rf_filtered"
anno.df_F = anno.df %>% filter((rf_prob>0.35) & (knn.zscore < 1.25))

anno.df_F <- anno.df_F %>% 
  left_join(select(st.df.v9, supertype_id_label, subclass_id_label), by=c("rf_pred"="supertype_id_label")) 

##########################################################################################
# # of genes detected per cell (HY-EA neuronal subclass)
ggplot(anno.df_F, aes(x=subclass_id_label, y=n_genes_by_counts_no_blanks, fill=subclass_id_label)) +
  geom_violin(width=1, linewidth=0.5) +
  # geom_boxplot(width=0.1, color="grey", alpha=0.2) +
  scale_fill_viridis(discrete = TRUE) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  scale_fill_manual(values=sclass.df$subclass_color[match(select.sc.HY_EA,sclass.df$subclass_id)]) +
  # ggtitle("A Violin wrapping a boxplot") +
  xlab("subclass_id_label") 

# Avg. mapping correlation (HY-EA neuronal subclass)
ggplot(anno.df_F, aes(x=subclass_id_label, y=flat_mmc_cluster_avg_correlation, fill=subclass_id_label)) +
  geom_violin(width=1, linewidth=0.5) +
  # geom_boxplot(width=0.1, color="grey", alpha=0.2) +
  scale_fill_viridis(discrete = TRUE) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  scale_fill_manual(values=sclass.df$subclass_color[match(select.sc.HY_EA,sclass.df$subclass_id)]) +
  # ggtitle("A Violin wrapping a boxplot") +
  xlab("subclass_id_label") 

##########################################################################################
# Relative distribution of subclass (averaged)
AP.loc = read.csv("AP_location_est.csv", header = TRUE)
AP_gropus = sort(unique(AP.loc$AP_gropus))
sc.all = sort(unique(anno.df_F$subclass_id_label))
num.sc = data.frame(0, nrow = length(sc.all), ncol = length(AP_gropus))
rownames(num.sc) = sc.all
colnames(num.sc) = AP_gropus
prop.sc = as.data.frame(num.sc)
for (i in 1:length(AP_gropus)) {
  temp.anno <- anno.df_F %>% filter(specimen %in% AP.loc$specimen[AP.loc$AP_gropus == (i-1)]) %>%
    group_by(subclass_id_label) %>% summarise(n=n())
  sdx = match(temp.anno$subclass_id_label,sc.all)
  num.sc[sdx,i] = temp.anno$n
  prop.sc[,i] = num.sc[,i]/sum(num.sc[,i])*100
}
write.csv(prop.sc, file = "prop.sc.csv")
