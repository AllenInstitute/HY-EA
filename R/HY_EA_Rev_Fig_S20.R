# HY_EA_Rev_Fig_S20.R
# Supplementary Fig. 6: supertypes with Fos activation detected only in behavior MERFISH.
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
source("merfish_plot.R")
source("reduceDimension_plot.R")
source("merfish_plot_outline.R")

############
## MERFISH plot preparation
############
###==================
### colors

cl.color <- setNames(
  clus.df$cluster_color,
  clus.df$cluster_id)

st.color <- setNames(
  sup.df$supertype_color, 
  sup.df$supertype_id)

sc.color <- setNames(
  sclass.df$subclass_color, 
  sclass.df$subclass_id)

class.color <- setNames(
  class.df$class_color, 
  class.df$class_id)

##########################################################################################
# DE Analysis (pre) - rf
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
temp.counts = t(merfish.data.norm[MERFISH.sample_id,genes.no_blanks])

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
fname_rf = paste0("path/to/AIT21_",querystr,"_",selected_label,".rfprob",pfix,".rda")
load(fname_rf)
sdx = match(anno.df$cell_id,y$sample_id)
anno.df$rf_prob = y$prob[sdx]
anno.df$label_pred = y$pred[sdx]

load(paste0("path/to/",str_scVI,".",querystr,".knn_avg_zscore.",cl.res,pfix,"_ref.centroid.rda"))
sdx = match(anno.df$cell_id,knn_avg_zscore_cor$sample_id)
anno.df$knn.dist = knn_avg_zscore_cor$raw.dist[sdx]
anno.df$knn.zscore = knn_avg_zscore_cor$raw.zscore[sdx]
anno.df$knn.avg_zscore = knn_avg_zscore_cor$avg.zscore[sdx]

data.use = "rf_filtered"
anno.df_F = anno.df %>% filter((rf_prob > 0.35) & (knn.zscore < 1.25))
label_pred_n = anno.df_F %>% group_by(label_pred) %>% summarise(n=n()) %>% pull(n)

if (cl.res == "supertype") {
  anno.df_F <- anno.df_F %>% 
    left_join(select(st.df.v9, supertype_id_label, supertype_id, subclass_id, subclass_id_label), by=c("label_pred"="supertype_id_label")) 
} else if (cl.res == "cluster") {
  anno.df_F <- anno.df_F %>% 
    left_join(select(cl.df.clean, cluster_id_label, supertype_id_label, subclass_id_label), by=c("label_pred"="cluster_id_label")) 
}

##########################################################################################
## cell-type plot (supertype)
ind_COI <- 1
ind_plot <- 1

SOI <- list(c("777974.12","777977.14","777981.14"),
            c("777974.12","777977.14","777981.14"),
            c("777973.08","777976.05","777980.03"),
            c("777974.09","777976.1","777981.1"))
list.COI <- list(c(440,487),c(552),c(531,534),c(339))
list.fname <- list("DMH-Gaba","DMH-Glut","LHA","MEA")

frac.crop = list(c(0.15,0.15,0.4,0),c(0.16,0.14,0.4,0),c(0.15,0.15,0.4,0),
                 c(0.15,0.15,0.4,0),c(0.16,0.14,0.4,0),c(0.15,0.15,0.4,0),
                 c(0.15,0.15,0.4,0),c(0.15,0.15,0.4,0),c(0.15,0.15,0.4,0),
                 c(0.15,0.15,0.45,0),c(0.15,0.15,0.45,0),c(0.15,0.15,0.45,0))

sdx <- match(SOI[[ind_COI]][ind_plot],exp.info$specimen)
specimen <- exp.info$specimen[sdx]
sections <- exp.info$experiment_id[sdx]
COI <- list.COI[[ind_COI]]

select.merfish = anno.df_F %>% 
  filter(section %in% sections) %>%
  filter(supertype_id %in% COI) 
select.cells = select.merfish %>% pull(cell_id)
length(select.cells)

pdf_fname <- paste0("MERFISH.beh.",specimen,".st_",list.fname[[ind_COI]],".pdf")

tmp.cl.color = st.color
tmp.cl.color[!names(st.color) %in% COI]= "gray85"

fg.cells=select.cells

if (!is_empty(fg.cells)) {
  p <- plot_sections(anno.df_F, 
                meta.f="supertype_id",
                meta.col=tmp.cl.color,
                select.cells=fg.cells, 
                sections=sections, 
                coord.to.use = "spatial_rotate",
                negative.y = T,
                frac.overlap = -0.015,
                # frac.overlap = 0.05,
                # plot.option = "all",
                plot.option = "crop",
                frac.crop = frac.crop[[ind_plot]],
                bg.color="gray85",
                fg.alpha=1, 
                fg.cex=1, 
                bg.cex=0.7, 
                bg.alpha=0.7, 
                ncol=1, 
                show.legend="none", 
                label.center=F,
                label.cex=0,
                label.repel=F,
                label.top=0, 
                raster=T, 
                dpi=400,
                combine.plots=F,
                plot.ccf = NULL
  )
}

pdf(file.path(outpath,pdf_fname),height=4.5,width=6)
p
dev.off()

##############################
## Fos expression plot
##############################
GOI <- c("Fos")
cm <- c(300)

temp.data <- log2(merfish.data.norm[select.cells,GOI]+1)

clim <- c(0,6)
colormap <- paletteer::paletteer_c("grDevices::Reds 2", n=cm, direction = -1)
bg.color="#d9d9d9"

temp.data <- temp.data[temp.data>0]

fg.cells <- names(temp.data)
ind.data <- findInterval(temp.data,pracma::linspace(clim[1],clim[2],cm))

cell.color <- setNames(
  matrix(bg.color, nrow = length(anno.df_F$cell_id), ncol = 1),
  anno.df_F$cell_id)
cell.color[fg.cells]= as.character(colormap[ind.data])

pdf_fname <- paste0("MERFISH.beh.",specimen,".",GOI,"_zoomed_",list.fname[[ind_COI]],".pdf")

if (!is_empty(fg.cells)) {
  p <- plot_sections(anno.df_F, 
                     meta.f="cell_id",
                     meta.col=cell.color,
                     select.cells=fg.cells, 
                     sections=sections, 
                     coord.to.use = "spatial_rotate",
                     negative.y = T,
                     frac.overlap = -0.015,
                     # frac.overlap = 0.05,
                     # plot.option = "all",
                     plot.option = "crop",
                     frac.crop = frac.crop[[ind_plot]],
                     bg.color=bg.color,
                     fg.alpha=1, 
                     fg.cex=1, 
                     bg.cex=0.7, 
                     bg.alpha=0.7, 
                     ncol=1, 
                     show.legend="none", 
                     label.center=F,
                     label.cex=0,
                     label.repel=F,
                     label.top=0, 
                     raster=T, 
                     dpi=400,
                     combine.plots=F,
                     plot.ccf = NULL
  )
}

pdf(file.path(outpath,pdf_fname),height=4.5,width=6)
p
dev.off()

