# HY_EA_Rev_Fig_S7_v2.R
# Extended Data Fig. 6: UMAPs before and after scVI integration (6a, via umap_pipeline.R) and
#   mapping-quality plots (6b-c: genes detected vs. z-scored kNN distance per dataset).
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
# Run R/final_revision/Step_0_Initialization.R first, including its MERFISH lines after
# line 105: it sets fpath_out_new, fpath_out, fpath_WB, fpath_R and the taxonomy and
# MERFISH tables used here. Labels (rf_AIT21_*) come from HY_EA.AIT21_all.rda, saved by
# R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R.
# Scripts are section-based / run interactively and share a workspace; see README.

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
load(file.path(fpath_WB,"comb.dat.rda"))
load(paste0(fpath_out,"/Cindy/umap_constellation/","cl.group.rda"))

source(file.path(fpath_R,"group_dot_plot_legend.R"))
source(file.path(fpath_R,"modified_add_group_xpos.R"))
source(file.path(fpath_bigcat, "plot_constellation.R"))
source(file.path(fpath_R,"umap.R"))

# confusion matrix - subclass (pre)
setwd(paste0(fpath_out_new,"/Fig_S7"))
refstr = "AIT21"
dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
fname.scVI = paste0("HY_EA.AIT21_",fname_post)
fpath_scVI = paste0(fpath_out_new,"/Analysis/scVI/",fname.scVI)

OUT_dir = fname_post
if(!file.exists(OUT_dir)) dir.create(OUT_dir, recursive = TRUE, showWarnings = FALSE)

#####################################################################################
# external data QC (e.g. gene.counts)
load(file.path(fpath_scVI,"HY_EA.AIT21_all.rda"))
meta <- HY_EA.AIT21_all@meta.data

dname_s <- c("Chen_MeA_2019","Knoedler_MeA_2022","Welch_BNST_2019","Knoedler_BNST_2022","OLeary_CEA_2022",
             "Moffit10x","Knoedler_POA_2022","Hrvatin_Preoptic_2020","wenDropseq","Wen10x","Morris10x",
             "RossiDropseq","Mickelsen10x","CampbellDropseq","Dowsett10xnuc","Rupp10x",
             "Kim_VMH_2019","Liu_VMH_2021","Affinati10x_2021","Knoedler_VMH_2022","Xu_PVN_2020","Flynn10x",
             "ChenDropseq","Mousebrainorg10x","LeeDropseq","KimDev10x","RomanovDev10x")
dname_all <- c("10xv2_ref","10xv3_ref","Beh_Multiome",dname_s)

meta.agg = as.data.frame(matrix(0,nrow=length(dname_all),ncol=3))
colnames(meta.agg) = c("nFeature_RNA","avg.zscore","Dataset")
for (i in 1:length(dname_all)) {
  ind = which(meta$Dataset == dname_all[i])
  temp.meta = meta[ind,]
  meta.agg[i,1] = median(temp.meta$nFeature_RNA)
  meta.agg[i,2] = median(temp.meta$zscore.avg.dist)
  meta.agg[i,3] = as.character(temp.meta$Dataset[1])
}
meta.agg$Dataset <- factor(meta.agg$Dataset, levels=dname_all)

cor.test(meta$nFeature_RNA,meta$zscore.avg.dist,method = 'pearson')  

cairo_pdf(file.path(OUT_dir,"Scatter_nFeature_avg.zscore.pdf"), height = 5, width = 5)
ggplot(meta.agg, aes(x=nFeature_RNA, y=avg.zscore, color=Dataset)) +
  geom_point(size=2.5) +
  scale_color_viridis(discrete = TRUE) +
  # scale_x_discrete(drop=FALSE,limits=c(),breaks=)
  geom_smooth(method=lm, linetype="dashed", color="red", fill="lightblue", alpha=0.3, linewidth=0.5) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 0, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  # ylim(0,10000) +
  xlab("nFeature_RNA") 
dev.off()

cairo_pdf(file.path(OUT_dir,"Scatter_nFeature_avg.zscore_label.pdf"),height=5,width=5)
ggplot(meta.agg, aes(x=nFeature_RNA, y=avg.zscore, color=Dataset)) +
  geom_point(size=2.5) +
  scale_color_viridis(discrete = TRUE) +
  # scale_x_discrete(drop=FALSE,limits=c(),breaks=)
  geom_text(aes(label=Dataset), size=2) + 
  geom_smooth(method=lm, linetype="dashed", color="red", fill="lightblue", alpha=0.3, linewidth=0.5) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 0, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  # ylim(0,10000) +
  xlab("nFeature_RNA") 
dev.off()

meta$Dataset <- factor(meta$Dataset, levels = dname_all)

cairo_pdf(file.path(OUT_dir,"Violin_plot_nFeature_RNA.pdf"),height=3.8,width=9.375)
ggplot(meta, aes(x=Dataset, y=nFeature_RNA, fill=Dataset)) +
  geom_violin(width=1.1, linewidth=0.5) +
  scale_fill_viridis(discrete = TRUE) +
  coord_cartesian(ylim = c(0, 10000)) + 
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  # scale_fill_manual(values=sclass.df$subclass_color[match(select.sc.HY_EA,sclass.df$subclass_id)]) +
  xlab("dataset") 
dev.off()

cairo_pdf(file.path(OUT_dir,"Violin_plot_raw.zscore.pdf"),height=3.8,width=9.375)
ggplot(meta, aes(x=Dataset, y=zscore.avg.dist, fill=Dataset)) +
  geom_violin(width=1.1, linewidth=0.5) +
  scale_fill_viridis(discrete = TRUE) +
  # coord_cartesian(ylim = c(0, 10000)) + 
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  xlab("dataset") 
dev.off()

###########################################################################################
# UMAP plot (ED Fig. 6a). The scVI latent is the "scvi" reduction stored by Step_4 (line 176).
source(file.path(fpath_R, "umap_pipeline.R"))
h5 <- hdf5r::H5File$new(file.path(fpath_scVI,"adata.h5ad"), "r")
scvi_genes <- h5_index(h5[["var"]]); h5$close_all()          # the notebook's 6000 genes

my_colors <- list(
  knn_zscore_flag         = c("> thr" = "red", "<= thr" = "grey70", "not computed" = "grey92"),
  zscore.avg.dist         = c("lightgrey", "red"),     # gradient from low to high values
  rf_AIT21_class_id_label = class.df                   # or setNames(class.df$class_color, class.df$class_id_label)
)

HY_EA.AIT21_all <- hyea_umaps(HY_EA.AIT21_all, "pre_scvi", out_dir = OUT_dir,
                              cl_df = cl.df, class_colors = class.df, subclass_colors = sclass.df,
                              batch_col = "Dataset", features = scvi_genes, knn_k = 0)
plot_umap(HY_EA.AIT21_all, "rf_AIT21_class_id_label", class.df, reduction = "pre_scvi",
          file = file.path(OUT_dir,"UMAP_not_integrated_rf_AIT21_class_id_label"))
HY_EA.AIT21_all <- hyea_umaps(HY_EA.AIT21_all, "post_scvi", out_dir = OUT_dir, scvi = "scvi",
                              cl_df = cl.df, class_colors = class.df, subclass_colors = sclass.df,
                              batch_col = "Dataset", features = scvi_genes, knn_k = 0, colors = my_colors)
save(HY_EA.AIT21_all,file=file.path(fpath_scVI,"HY_EA.AIT21_all.rda"))

###########################################################################################
# optional: copy the RF labels into the scVI AnnData file
LOI <- c("rf_AIT21_cluster_id","rf_AIT21_cluster_id_label","rf_AIT21_supertype_id","rf_AIT21_supertype_id_label",
         "rf_AIT21_subclass_id","rf_AIT21_subclass_id_label","rf_AIT21_class_id","rf_AIT21_class_id_label",
         "rf_AIT21_cluster_prob","avg.dist2ref","zscore.avg.dist","knn_zscore_flag")   # as in Step_4
meta <- HY_EA.AIT21_all@meta.data 
ann <- anndata::read_h5ad(file.path(fpath_scVI,"adata.h5ad"))
anno.df <- ann$obs
sample_id.h5ad <- rownames(anno.df)
anno.df[,LOI] <- meta[sample_id.h5ad, LOI, drop = FALSE]
ann$obs <- anno.df
anndata::write_h5ad(ann, file.path(fpath_scVI,"adata_RF.h5ad"))
rm(ann,meta); gc()

  