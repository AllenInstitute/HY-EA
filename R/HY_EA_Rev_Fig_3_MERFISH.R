# HY_EA_Rev_Fig_3_MERFISH.R
# Figure 3c-d, female sexual behavior: differential activity scores imputed onto female forebrain MERFISH sections.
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
source("path/to/merfish_plot.R")
source("path/to/reduceDimension_plot.R")
source("path/to/merfish_plot_outline.R")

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

cl.color.AC <- read.csv("path/to/AC.color.cl.csv", header = TRUE)
ind_beh_all = c(3,4,6,7,8,10)
beh_name <- colnames(cl.color.AC)[ind_beh_all]

setnames(merfish.anno.F,
         c("flat_CDM_class_name","flat_CDM_subclass_name","flat_CDM_supertype_name","flat_CDM_cluster_name"),
         c("class_id_label","subclass_id_label","supertype_id_label","cluster_id_label"))
merfish.anno = merfish.anno.F

merfish.anno <- merfish.anno %>% left_join(class.df[,c("class_id_label", "class_id")]) %>%
  left_join(sclass.df[,c("subclass_id_label", "subclass_id")]) %>% 
  left_join(sup.df[,c("supertype_id_label", "supertype_id")]) %>% 
  left_join(clus.df[,c("cluster_label", "cluster_id")], by=c("cluster_id_label"="cluster_label"))

##############################
## Activity score plot (Fig.6C-D)
##############################
outpath = file.path(getwd(), "plots/MERFISH")

SOI <- c("1198980496","1198980499","1198980502","1198980505","1198980544")
frac.crop = list(c(0.5,0.35,0.75,0),c(0.485,0.35,0.7,0.05),c(0.5,0.35,0.7,0),
                 c(0.5,0.35,0.7,0),c(0.35,0.36,0.55,0.02))

ind_plot <- 4

  ind_beh <- 3
  sections <- SOI[ind_plot]

  ind_COI = which(cl.color.AC[,ind_beh_all[ind_beh]] != "#d3d3d3")
  COI.cl.df <- cl.df %>% filter(cluster_id %in% cl.color.AC$cluster_id[ind_COI])
  # COI.cl.df <- cl.df %>% filter(cluster_id %in% cl.color.AC$cluster_id)
  pdf_fname <- paste0("AC.cl.MERFISH.",sections,".",beh_name[ind_beh],"_F.pdf")
  
  select.cl <- COI.cl.df %>% pull(cluster_id)

  tmp.cl.color = cl.color
  tmp.cl.color[!names(cl.color) %in% select.cl]= "gray85"
  sdx_1 = match(select.cl,names(cl.color))
  sdx_2 = match(select.cl,cl.color.AC$cluster_id)
  tmp.cl.color[sdx_1] = cl.color.AC[sdx_2,ind_beh_all[ind_beh]]
  
  select.merfish = merfish.anno %>% 
    filter(cluster_id %in% select.cl)
  select.cells = select.merfish %>% pull(cell_id)
  
  sec <- select.merfish %>%
    filter(section %in% sections) %>%
    group_by(section) %>% 
    summarise(n=n()) %>%
    arrange(desc(n)) %>%
    slice(1) %>%
    pull(section)
  
  N= length(sections)
  nrow = 1
  ncol = round(N/nrow)
  ht = nrow*2
  wt = ncol*(2/1.25)
  
  fg.cells=select.cells
  
  pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
  plot_sections(merfish.anno, 
                # meta.f="supertype_id",
                # meta.col=tmp.st.color,
                meta.f="cluster_id",
                meta.col=tmp.cl.color,
                select.cells=fg.cells, 
                sections=sections, 
                coord.to.use = "global",
                negative.y = F,
                frac.overlap = -0.015,
                # frac.overlap = 0.05,
                # plot.option = "right",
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

##############################
## cell-type plot(cluster) (Fig.6C-D)
##############################

ind_COI = which(cl.color.AC[,ind_beh_all[ind_beh]] != "#d3d3d3")
COI.cl.df <- cl.df %>% filter(cluster_id %in% cl.color.AC$cluster_id[ind_COI])
# COI.cl.df <- cl.df %>% filter(cluster_id %in% cl.color.AC$cluster_id)
pdf_fname <- paste0("AC.cl.df.MERFISH.",sections,".",beh_name[ind_beh],"_F.pdf")

select.cl <- COI.cl.df %>% pull(cluster_id)

select.merfish = merfish.anno %>% 
  filter(section %in% sections) %>%
  filter(cluster_id %in% select.cl) 
thr = nrow(select.merfish)*0.0175
if (thr < 20) {
  thr = 20
}
select.cl = select.merfish %>% 
  group_by(cluster_id) %>% 
  summarise(n=n()) %>%
  arrange(desc(n)) %>% 
  na.omit() %>%
  filter(n>thr) %>%
  pull(cluster_id)

tmp.cl.color = cl.color
tmp.cl.color[!names(cl.color) %in% select.cl]= "gray85"

select.merfish = merfish.anno %>% 
  filter(cluster_id %in% select.cl)
select.cells = select.merfish %>% pull(cell_id)

sec <- select.merfish %>%
  filter(section %in% sections) %>%
  group_by(section) %>% 
  summarise(n=n()) %>%
  arrange(desc(n)) %>%
  slice(1) %>%
  pull(section)

fg.cells=select.cells

pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              # meta.f="supertype_id",
              # meta.col=tmp.st.color,
              meta.f="cluster_id",
              meta.col=tmp.cl.color,
              select.cells=fg.cells, 
              sections=sections, 
              coord.to.use = "global",
              negative.y = F,
              frac.overlap = -0.015,
              # frac.overlap = 0.05,
              # plot.option = "right",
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

# cell-type plot(class)
select.class = select.class.HY_EA
tmp.color = class.color
tmp.color[!names(class.color) %in% select.class]= "gray85"

select.merfish = merfish.anno %>% 
  filter(class_id %in% select.class)
fg.cells = select.merfish %>% pull(cell_id)

pdf_fname <- paste0(sections,".HY_EA_class_F.pdf")
pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              meta.f="class_id",
              meta.col=tmp.color,
              select.cells=fg.cells, 
              sections=sections, 
              coord.to.use = "global",
              negative.y = F,
              frac.overlap = -0.015,
              # frac.overlap = 0.05,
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
              raster=F, 
              dpi=400,
              combine.plots=F,
              plot.ccf = NULL,
)
dev.off()

# cell-type plot(subclass)
select.sc = select.sc.HY_EA
tmp.color = sc.color
tmp.color[!names(sc.color) %in% select.sc]= "gray85"

select.merfish = merfish.anno %>% 
  filter(subclass_id %in% select.sc)
fg.cells = select.merfish %>% pull(cell_id)

pdf_fname <- paste0(sections,".HY_EA_sc_F.pdf")
pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              meta.f="subclass_id",
              meta.col=tmp.color,
              select.cells=fg.cells, 
              sections=sections, 
              coord.to.use = "global",
              negative.y = F,
              frac.overlap = -0.015,
              # frac.overlap = 0.05,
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
              raster=F, 
              dpi=400,
              combine.plots=F,
              plot.ccf = NULL,
)
dev.off()

# plot(blank)
select.class = c(1)
tmp.color = class.color
tmp.color[!names(class.color) %in% select.class]= "gray85"

select.merfish = merfish.anno %>% 
  filter(class_id %in% select.class)
fg.cells = select.merfish %>% pull(cell_id)

pdf_fname <- paste0(sections,".HY_EA_blank.pdf")
pdf(file.path(outpath,pdf_fname),height=2*ht,width=2*wt)
plot_sections(merfish.anno, 
              meta.f="class_id",
              meta.col=tmp.color,
              select.cells=fg.cells, 
              sections=sections, 
              coord.to.use = "global",
              negative.y = F,
              frac.overlap = -0.015,
              # frac.overlap = 0.05,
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
              raster=F, 
              dpi=400,
              combine.plots=F,
              plot.ccf = c("PMd-PMv", "VMH", "ARH", "DMH", "TU", "MEA", "CEA", "PVH", "AHN-ASO",
                           "RCH", "SCH", "MPN", "AVPV"),
              ccf.column = "plot_level2"
)
dev.off()
