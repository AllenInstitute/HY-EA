# HY_EA_Rev_Fig_S15.R
# MERFISH sections of maternal-behavior supertypes (not a figure of the final manuscript).
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

# .libPaths(...)   # NOTE: set your R library path(s) here if needed

library(ggplot2)
library(ggfun)
library(matrixStats)

library(ggraph)
library(igraph)
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)
options(stringsAsFactors = FALSE)

#####################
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

st.color.AC <- read.csv("AC.color.st.csv", header = TRUE)
ind_beh_all = c(11)
beh_name <- colnames(st.color.AC)[ind_beh_all]

##############################
## cell-type plot(supertype) (Fig.S15B-C)
##############################
COI.pos <- t(as.matrix(read.csv("COI_st_id_pos.csv", header = FALSE)))
COI.neg <- t(as.matrix(read.csv("COI_st_id_neg.csv", header = FALSE)))

ind_plot <- 1
COI <- COI.pos; pfix <- "Act"
COI <- COI.neg; pfix <- "Inh"

outpath = file.path(getwd(), "MERFISH")
ht = 2*2; wt = 2*2/1.25

SOI <- c("1199651036","1199651039","1199651042","1199651045",
         "1199651048","1199651054","1199651057","1199651060",
         "1199651063","1199651066","1199651069")
frac.crop = list(c(0.15,0.15,0.5,0),c(0.15,0.15,0.5,0),c(0.15,0.15,0.5,0),c(0.15,0.15,0.5,0),
                 c(0.15,0.15,0.5,0),c(0.15,0.15,0.5,0),c(0.15,0.15,0.5,0),c(0.15,0.15,0.5,0),
                 c(0.15,0.15,0.5,0),c(0.15,0.15,0.5,0),c(0.15,0.15,0.5,0))
sections <- SOI[ind_plot]

select.merfish = merfish.anno %>% 
  filter(section %in% sections) %>%
  filter(supertype_id %in% COI) 

thr = nrow(select.merfish)*0.0175
if (thr < 20) {
  thr = 20
}
select.st = select.merfish %>% 
  group_by(supertype_id) %>% 
  summarise(n=n()) %>%
  arrange(desc(n)) %>% 
  na.omit() %>%
  filter(n>thr) %>%
  pull(supertype_id)

tmp.st.color = st.color
tmp.st.color[!names(st.color) %in% select.st]= "gray85"

select.merfish = merfish.anno %>% 
  filter(supertype_id %in% select.st)
fg.cells = select.merfish %>% pull(cell_id)

pdf_fname <- paste0("st.label.maternal.MERFISH.",sections,".",pfix,".pdf")
pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              meta.f="supertype_id",
              meta.col=tmp.st.color,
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
              fg.cex=0.9, 
              bg.cex=0.7, 
              bg.alpha=0.7, 
              ncol=ncol, 
              show.legend="none", 
              label.center=T,
              label.cex=4,
              label.repel=T,
              label.top=4, 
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

pdf_fname <- paste0("st.label.maternal.MERFISH.",sections,".",pfix,"_no_label.pdf")
pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              meta.f="supertype_id",
              meta.col=tmp.st.color,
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
              fg.cex=0.9, 
              bg.cex=0.7, 
              bg.alpha=0.7, 
              ncol=ncol, 
              show.legend="none", 
              label.center=F,
              label.cex=0,
              label.repel=F,
              label.top=0, 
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

