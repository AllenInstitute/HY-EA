# HY_EA_Rev_Fig_S16_MERFISH.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# Replaced by R/HY_EA_Rev_Fig_S16_v3.R, which also writes the non-neuronal cell-type tables and
# metadata used for ED Fig. 13a and uses the Step_4 RF labels.
# Extended Data Fig. 13b-e: behaviorally activated non-neuronal clusters on MERFISH sections (ROI-1 to ROI-4).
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
## cell-type plot (cluster)
##############################
ind_COI <- 3
ind_plot <- 1

list.COI <- list(c(5246,5250),c(5255,5256),c(5214),c(5293,5294))
SOI <- c("1199651072","1199651066","1199651048","1199651042")
frac.crop = list(rbind(c(0.25,0.25,0.4,0),c(0.25,0.25,0.5,0),c(0.45,0.48,0.75,0),c(0.44,0.49,0.75,0)),
                 rbind(c(0.25,0.25,0.4,0),c(0.45,0.45,0.68,0.03),c(0.45,0.48,0.75,0),c(0.44,0.49,0.75,0)),
                 rbind(c(0.25,0.25,0.4,0),c(0.25,0.25,0.5,0),c(0.45,0.48,0.75,0),c(0.44,0.49,0.75,0)),
                 rbind(c(0.25,0.25,0.6,0),c(0.25,0.25,0.65,0),c(0.3,0.3,0.7,0),c(0.25,0.3,0.7,0)))
select.cl <- list.COI[[ind_COI]]
sections <- SOI[ind_plot]

select.cells = merfish.anno %>% filter(cluster_id %in% select.cl) %>% pull(cell_id)

pdf_fname <- paste0("MERFISH.ccf.ROI-",ind_plot,".cluster_",ind_COI,".pdf")

tmp.cl.color = cl.color
tmp.cl.color[!names(cl.color) %in% select.cl]= "gray85"

fg.cells=select.cells
outpath = file.path(getwd(), "MERFISH")

if (!is_empty(fg.cells)) {
  pdf(file.path(outpath,pdf_fname),height=4,width=3)
  plot_sections(merfish.anno, 
                meta.f="cluster_id",
                meta.col=tmp.cl.color,
                select.cells=fg.cells, 
                sections=sections, 
                coord.to.use = "global",
                negative.y = F,
                # frac.overlap = -0.015,
                frac.overlap = 0.05,
                # plot.option = "all",
                plot.option = "crop",
                frac.crop = frac.crop[[ind_COI]][ind_plot,],
                bg.color="gray85",
                fg.alpha=1, 
                fg.cex=1, 
                bg.cex=0.5, 
                bg.alpha=0.6, 
                ncol=1, 
                show.legend="none", 
                label.center=F,
                label.cex=0,
                label.repel=F,
                label.top=0, 
                raster=F, 
                dpi=400,
                combine.plots=T,
                # plot.ccf = roi.ccf[[ind_plot]],
                plot.ccf = NULL,
                # ccf.column = "CCF_level2",
                ccf.column = "plot_level2"
  )
  dev.off()
}

