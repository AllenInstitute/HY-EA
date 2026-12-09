# HY_EA_Rev_Fig_1.R
# Figure 1f: MERFISH sections showing shared clusters of the HEAD network.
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

setwd(paste0(fpath_out,"/Fig_1"))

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

##############################
## cell-type plot(cluster) (Fig.1B)
##############################
ind_plot <- 1
SOI <- c("1199651066","1199651063","1199651045","1199651039")
frac.crop = list(c(0.35,0.35,0.42,0.2),c(0.33,0.37,0.55,0.1),
                 c(0.6,0.2,0.65,0.05),c(0.6,0.2,0.65,0.05))

COI = c(1290,1297,1306,1227,1231)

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
tmp.cl.color[match(as.character(c(1290,1306,1227,1231)),names(cl.color))]= c("#4467C4","#87CEFB","#FFB6C1","#FF7700")

fg.cells=select.cells

wt = 2/1.25; ht=2
pdf_fname <- paste0("HEAD.cl.MERFISH.",sections,"_adj.pdf")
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
              fg.cex=1.75, 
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

