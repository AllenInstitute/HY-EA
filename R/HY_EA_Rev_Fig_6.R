# HY_EA_Rev_Fig_6.R
# Figure 6a (CCF heatmap data) and Figure 6b (MERFISH sections): shared clusters of the HEAD network.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

# .libPaths(...)   # NOTE: set your R library path(s) here if needed

library(ggfun)
library(matrixStats)
library(ggraph)
library(igraph)
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)
options(stringsAsFactors = FALSE)

#################################################################################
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
source("path/to/merfish_plot.R")
source("path/to/reduceDimension_plot.R")
source("path/to/merfish_plot_outline.R")

###==================
### colors

cl.color <- setNames(
  clus.df$cluster_pal,
  clus.df$cluster_id)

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

####################################################################################
# % of cells mapped onto CCF structures (cluster)
tmp <- read.csv("Fig_6_COI.csv", header = TRUE)
COI = tmp$cluster_id
COI.df = cl.df %>% filter(cluster_id %in% COI)
sdx = match(COI,COI.df$cluster_id)
COI.df = COI.df[sdx,]

merfish.anno.HY_EA = merfish.anno.ccf %>% 
  filter(class_id_label %in% class.df.HY_EA$class_id_label)

CCF_freq.HY_EA <- table(merfish.anno.HY_EA$structure_acronym)
CCF_freq.HY_EA[CCF_freq.HY_EA>0]

merfish.anno.HY_EA$structure_acronym_adj = as.matrix(merfish.anno.HY_EA$structure_acronym)
pre.label <- c("MMd","MMl","MMm","MMme","MMp")
post.label <- c("MM","MM","MM","MM","MM")
sdx <- match(merfish.anno.HY_EA$structure_acronym,pre.label)
ind_sdx <- which(!is.na(sdx))
merfish.anno.HY_EA$structure_acronym_adj[ind_sdx] = post.label[sdx[ind_sdx]]
table(merfish.anno.HY_EA$structure_acronym_adj)

roi.label <- c("AAA","CEAc","CEAl","CEAm","MEA","SI","MA","NDB","BST","SO","PVH","PVa","PVi","ARH",
               "ADP","AVP","AVPV","MEPO","MPO","VMPO","VLPO","PS","PVpo","SBPV","SCH","SFO","DMH","PVp",
               "MPN","AHN","PVHd","VMH","PH","TMd","TMv","PMd","PMv","SUM","LM","MM",
               "LPO","LHA","PeF","RCH","TU","PSTN","STN","ZI","RT","LGv")

select.merfish = merfish.anno.HY_EA %>% 
  filter(structure_acronym_adj %in% roi.label)
num_ROI <- select.merfish %>%
  group_by(structure_acronym_adj) %>% 
  summarise(n=n()) %>%
  pull(n,structure_acronym_adj)
sdx = match(roi.label,names(num_ROI))
num_ROI <- num_ROI[sdx]

num_cl.ccf <- matrix(0,nrow = length(roi.label), ncol = nrow(COI.df))
rownames(num_cl.ccf) <- roi.label
colnames(num_cl.ccf) <- COI.df$cluster_id_label
for (i in 1:length(roi.label)) {
  for (j in 1:nrow(COI.df)) {
    sec <- select.merfish %>%
      filter(cluster_id_label %in% COI.df$cluster_id_label[j]) %>%
      filter(structure_acronym_adj %in% roi.label[i]) %>%
      pull(cell_id)
    num_cl.ccf[i,j] <- length(sec)
  }
}

norm_cl.ccf = num_cl.ccf
for (i in 1:ncol(num_cl.ccf)) {
  norm_cl.ccf[,i] = norm_cl.ccf[,i]/colSums(num_cl.ccf)[i]*100  
}

ROI = c("CEAm","MEA","SI","BST","AVPV","MPO","VMPO","PVpo",
        "MPN","SBPV","AHN","PVHd","VMH","LHA","PeF","RCH")
write.csv(norm_cl.ccf, file = file.path(getwd(),"norm_COI.ccf_all.csv"))
write.csv(norm_cl.ccf[ROI,], file = file.path(getwd(),"norm_COI.ccf.csv"))

##############################
## cell-type plot(cluster) (Fig.6B)
##############################
ind_plot <- 1
SOI <- c("1199651066","1199651063","1199651057","1199651054",
         "1199651048","1199651045","1199651042","1199651039","1199651036")
frac.crop = list(c(0.35,0.35,0.52,0),c(0.32,0.38,0.52,0),c(0.33,0.37,0.6,0),c(0.33,0.37,0.6,0),
                 c(0.48,0.22,0.6,0),c(0.47,0.23,0.6,0),c(0.47,0.23,0.6,0),c(0.49,0.21,0.6,0),c(0.17,0.52,0.6,0))

# COI = c(1281,1290,1297,1306,1307,1310,1198,1203,1237,1893,1894,1900,
#         1650,1655,1660,1677,2295,2297,2299,2300,2312,2314)
COI = c(1281,1290,1297,1306,1198,1227,1221,1231,1893,1894,1900,
        1650,1655,1677,2297,2299,2312,2314)

COI.cl.df <- cl.df %>% filter(cluster_id %in% COI)
outpath = file.path(getwd(), "MERFISH")

select.cl <- as.character(COI)
sections <- SOI[ind_plot]

select.merfish = merfish.anno %>% 
  filter(section %in% sections) %>%
  filter(cluster_id %in% select.cl) 
select.cells = select.merfish %>% pull(cell_id)

tmp.cl.color = cl.color
tmp.cl.color[!names(cl.color) %in% select.cl]= "gray85"

fg.cells=select.cells

wt = 2/1.25; ht=2
pdf_fname <- paste0("HEAD.cl.MERFISH.",sections,".pdf")
pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              meta.f="cluster_id",
              meta.col=tmp.cl.color,
              select.cells=fg.cells, 
              sections=sections, 
              coord.to.use = "global",
              negative.y = F,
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
              ncol=ncol, 
              show.legend="none", 
              label.center=T,
              label.cex=3,
              label.repel=T,
              label.top=3, 
              raster=T, 
              dpi=400,
              combine.plots=F,
              plot.ccf = NULL,
              # plot.ccf = c("PMd-PMv", "VMH", "ARH", "DMH", "TU", "MEA", "CEA", "PVH", "AHN-ASO",
              #              "RCH", "SCH", "MPN", "AVPV"),
              # ccf.column = "CCF_level2",
              ccf.column = "plot_level2"
)
dev.off()

all.cells = merfish.anno %>% pull(cell_id)
pdf_fname <- paste0("HEAD.cl.MERFISH.",sections,"_sc.pdf")
pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              meta.f="subclass_id",
              meta.col=sc.color,
              select.cells=all.cells, 
              sections=sections, 
              coord.to.use = "global",
              negative.y = F,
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
              ncol=ncol, 
              show.legend="none", 
              label.center=F,
              label.cex=0,
              label.repel=F,
              label.top=0, 
              raster=F, 
              dpi=400,
              combine.plots=F,
              plot.ccf = NULL,
              # plot.ccf = c("PMd-PMv", "VMH", "ARH", "DMH", "TU", "MEA", "CEA", "PVH", "AHN-ASO",
              #              "RCH", "SCH", "MPN", "AVPV"),
              # ccf.column = "CCF_level2",
              ccf.column = "plot_level2"
)
dev.off()

pdf_fname <- paste0("HEAD.cl.MERFISH.",sections,"_class.pdf")
pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              meta.f="class_id",
              meta.col=class.color,
              select.cells=all.cells, 
              sections=sections, 
              coord.to.use = "global",
              negative.y = F,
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
              ncol=ncol, 
              show.legend="none", 
              label.center=F,
              label.cex=0,
              label.repel=F,
              label.top=0, 
              raster=F, 
              dpi=400,
              combine.plots=F,
              plot.ccf = NULL,
              # plot.ccf = c("PMd-PMv", "VMH", "ARH", "DMH", "TU", "MEA", "CEA", "PVH", "AHN-ASO",
              #              "RCH", "SCH", "MPN", "AVPV"),
              # ccf.column = "CCF_level2",
              ccf.column = "plot_level2"
)
dev.off()

