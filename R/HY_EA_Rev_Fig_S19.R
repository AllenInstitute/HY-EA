# HY_EA_Rev_Fig_S19.R
# Extended Data Fig. 16a-b: Fos expression on behavior MERFISH sections; Wilcoxon DE of Fos used in 16c-d.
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

####################################################################################
# load the data (at first)
ann = read_h5ad("path/to/whole_ad.h5ad")
merfish.anno = ann$obs
merfish.anno$cell_id = ann$obs_names
rownames(merfish.anno) = merfish.anno$cell_id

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
save(merfish.anno, file=paste0("path/to/",pre_mfish[4],".anno.rda"))
save(merfish.data, file=paste0("path/to/",pre_mfish[4],".data.rda"))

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

save(merfish.anno.qc, file=paste0("path/to/",pre_mfish[4],".anno.qc.rda"))
save(merfish.data.count, file=paste0("path/to/",pre_mfish[4],".data.count.rda"))
save(merfish.data.norm, file=paste0("path/to/",pre_mfish[4],".data.norm.rda"))
rm(ann)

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

####################################################################################
# DE - MERFISH 
test.use <- c("wilcox")
latent.var <- NULL

tmp = read.csv(paste0("path/to/",str_scVI,".",querystr,"_",cl.res,"_",data.use,"_",pfix,".csv"), 
               header = TRUE)
temp.clusters = tmp[,2]
temp.fname <- stringr::str_replace_all(temp.clusters, "/", "-")
ident.Exp_con <- c("Exp_con")

rf.cl = as.matrix(anno.df_F$label_pred)
names(rf.cl) = anno.df_F$cell_id
sub_sample = sample_cells(rf.cl, nsub, seed=1)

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
  
  temp.data <- subset(temp.data.k, cells = intersect(sample_id,sub_sample))
  
  Idents(temp.data) <- ident.Exp_con
  if (length(row.names(table(temp.data@active.ident))) == 3) {
    for (m in 1:nrow(ind_Exp_con)) {
      DE <- FindMarkers(temp.data, ident.1 = COI[ind_Exp_con[m,2]], ident.2 = COI[ind_Exp_con[m,1]],
                        min.pct=0, test.use = test.use, latent.var = latent.var)  

      write.csv(DE, file = paste0(temp.fname[k],"_",ind_Exp_con[m,1],"_",ind_Exp_con[m,2],".csv"))
    }   
  }
}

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

##############################
## Gene expression plot (ED Fig. 16a-b)
##############################
GOI <- c("Fos")
SOI <- c("777973.17","777976.14","777981.12","777974.01","777976.03","777980.01",
         "777973.05","777979.02")
ind_plot <- 1
list.COI <- list(c(128:129),c(106,124))
# list.COI <- list(c(128:129),c(11:16))
ind_COI <- 2

frac.crop = list(c(0.37,0.39,0.75,0.05),c(0.37,0.39,0.79,0.01),c(0.39,0.37,0.75,0.04),
                 c(0.36,0.34,0.7,0),c(0.34,0.36,0.68,0.02),c(0.35,0.35,0.7,0.04),
                 c(0.34,0.36,0.65,0.01),c(0.36,0.34,0.68,0.01))
# frac.crop = list(c(0.2,0.2,0.5,0),c(0.2,0.2,0.45,0),c(0.2,0.2,0.45,0),
#                  c(0.25,0.25,0.4,0),c(0.25,0.25,0.4,0),c(0.2,0.2,0.4,0))

sdx <- match(SOI[ind_plot],exp.info$specimen)
specimen <- exp.info$specimen[sdx]
sections <- exp.info$experiment_id[sdx]

anno.df <- merfish.anno.qc %>% filter(section %in% sections) %>%
  left_join(select(sc.df.v9, subclass_id_label, subclass_id, class_id), by=c("flat_mmc_subclass_name"="subclass_id_label"))

select.merfish = anno.df
select.cells = select.merfish %>% pull(cell_id)

cm <- c(300)
temp.data <- log2(merfish.data.norm[select.cells,GOI]+1)

clim <- c(0,6)
colormap <- paletteer::paletteer_c("grDevices::Reds 2", n=cm, direction = -1)
bg.color=colormap[1]

temp.data <- temp.data[temp.data>0]

fg.cells <- names(temp.data)
ind.data <- findInterval(temp.data,pracma::linspace(clim[1],clim[2],cm))

cell.color <- setNames(
  matrix(bg.color, nrow = length(anno.df$cell_id), ncol = 1),
  anno.df$cell_id)
cell.color[fg.cells]= as.character(colormap[ind.data])

pdf_fname <- paste0("MERFISH.beh.",specimen,".",GOI,"_zoomed_",ind_plot,".pdf")

if (!is_empty(fg.cells)) {
  p <- plot_sections(anno.df, 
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
                     fg.cex=0.9, 
                     bg.cex=0.9, 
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
color.bar <- function(lut, min, max=-min, nticks=11, ticks=seq(min, max, len=nticks), title='') {
  scale = (length(lut)-1)/(max-min)
  
  plot(c(0,10), c(min,max), type='n', bty='n', xaxt='n', xlab='', yaxt='n', ylab='', main=title)
  axis(2, ticks, las=1)
  for (i in 1:(length(lut)-1)) {
    y = (i-1)/scale + min
    rect(0,y,10,y+1/scale, col=lut[i], border=NA)
  }
}
p <- color.bar(colormap, clim[1], clim[2])
# pdf(file.path(outpath,"colorbar.pdf"),height=1,width=0.2)
p
# dev.off()



