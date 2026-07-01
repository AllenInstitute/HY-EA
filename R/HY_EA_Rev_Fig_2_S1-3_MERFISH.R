# HY_EA_Rev_Fig_2_S1-3_MERFISH.R
# Figure 2 & Extended Data Figs. 1-3: MERFISH spatial panels.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular, anatomical, and functional organization of neuronal
# types in the hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(ggfun)
library(matrixStats)
library(ggraph)
library(igraph)
#theme_set(theme_void())
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)
options(stringsAsFactors = FALSE)

#####################
load("path/to/cl.group.rda")

# HY-EA_GABA1
prefix = names(cl.group)[2] 
list.subclass.id <- list(c(79,81,85,90),c(66,78,86,89),c(73,74,78,83,86,87,88),c(76,77,79,80,89,90),
                         c(73,74,82,87,89),c(75,81,84,85,90),c(73,74,76,79,80,82),c(74,75,76,79))
SOI <- c("1199651075","1199651075","1199651066","1199651066","1199651057","1199651057",
         "1199651048","1199651036")

# HY-EA_GABA2
prefix = names(cl.group)[3]
list.subclass.id <- list(c(106),c(93,98,100),c(94,97,99,101),
                         c(91,93,98,100,103,104),c(96,97,99,101,102),
                         c(92,101,104,105,107,109),c(91,93,95,97,102,103,108))
SOI <- c("1199651066","1199651057","1199651057",
         "1199651048","1199651048","1199651036","1199651036")

# HY-EA_Glut
prefix = names(cl.group)[4] 
list.subclass.id <- list(c(110,114,115,116,118,119,142),c(111,114,116,117,118,119,121,124,131,133),
                         c(113,114,117,118,119,121,132,133,142),c(112,113,114,117,120,122,126,127,129,130,131,132,133,139),
                         c(114,121,125,127,130,135,140,141),c(113,123,126,128,134,136,137,138,139),
                         c(141,143,144))
SOI <- c("1199651075","1199651066","1199651057","1199651048",
         "1199651036","1199651036","1199651024")

#####################
setwd(paste0(fpath_out,"/Fig_2/MERFISH/"))
outpath = file.path(getwd(),prefix)

if(!file.exists(outpath)){
  dir.create(outpath)
} else{
  print("outpath exists")
}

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

############
## load updated annos from gsheet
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
## cell-type plot(subclass)
##############################
ind_plot <- 7
# ccf.list <- list(c("AVP-MPO-PD","ACB","BST-BAC","MPN","LPO","SI"))
sections <- SOI[ind_plot]

# cell-type plot(class)
select.subclass = list.subclass.id[[ind_plot]]
tmp.color = sc.color
tmp.color[!names(sc.color) %in% select.subclass]= "gray85"

select.merfish = merfish.anno %>% 
  filter(subclass_id %in% select.subclass)
fg.cells = select.merfish %>% pull(cell_id)

pdf_fname <- paste0(prefix,"_subclass_",ind_plot,".pdf")
pdf(file.path(outpath,pdf_fname),height=5,width=5)
plot_sections(merfish.anno, 
              meta.f="subclass_id",
              meta.col=tmp.color,
              select.cells=fg.cells, 
              sections=sections, 
              coord.to.use = "global",
              negative.y = F,
              frac.overlap = -0.015,
              # frac.overlap = 0.05,
              plot.option = "All",
              frac.crop = frac.crop[[ind_plot]],
              bg.color="gray85",
              fg.alpha=1, 
              fg.cex=0.9, 
              bg.cex=0.2, 
              bg.alpha=0.5, 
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
              # plot.ccf = ccf.list[[ind_plot]],
              # ccf.column = "CCF_level2",
              # ccf.column = "plot_level2"
)
dev.off()

##############################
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

############
## cell-type plot(subclass)
############

## filter out specific regions
# rois <- c( "STRd", "STRv", "PAL",     "STR"   , "CTXsp"   ,  "sAMY")
# merfish.anno <- merfish.anno %>% filter(plot_level1 %in% rois)

subclasses <- c(73)
COI.cl.df <- cl.df %>% filter(subclass_id %in% subclasses)
supertypes <- unique(COI.cl.df$supertype_id_label)

sections <- c("1199651045","1199651042","1199651039")
# sections <- stringr::str_split(sections, " ")[[1]]
# sections <- sections[sections != ""]


for(sb in subclasses){
    # sb = subclasses[1]
    print(sb)
    
    select.cl <- COI.cl.df$cluster_id
    select.cl <- cl.df %>% filter(cluster_id %in% select.cl & subclass_id == sb) %>% pull(cluster_id)
    select.st <- cl.df %>% filter(cluster_id %in% select.cl) %>% pull(supertype_id) %>% unique
    tmp.st.color = st.color
    tmp.st.color[!names(st.color) %in% select.st]= "grey70"
    select.sc <- cl.df %>% filter(cluster_id %in% select.cl) %>% pull(subclass_id) %>% unique
    tmp.sc.color = sc.color
    tmp.sc.color[!names(sc.color) %in% select.sc]= "grey70"
    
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
    ht = nrow*3
    wt = ncol*(3/1.25)
    
    fg.cells=select.cells
    
    if(length(sections) > 0){
      #pdf(file.path(outpath,paste0(sts,".merfish.pdf")),height=ht,width=wt)
      png(file.path(outpath,paste0(sb,".merfish.png")),height=ht*100,width=wt*100)
      plot_sections(merfish.anno, 
                    # meta.f="subclass_id", 
                    # meta.col=tmp.sc.color, 
                    meta.f="supertype_id",
                    meta.col=tmp.st.color,
                    select.cells=fg.cells, 
                    sections=sections, 
                    coord.to.use = "global",
                    negative.y = F,
                    frac.overlap = -0.015,
                    # frac.overlap = 0.05,
                    # plot.option = "right",
                    plot.option = "crop",
                    frac.crop = c(0.5,0.25,0.65,0),
                    bg.color="gray85",
                    fg.alpha=1, 
                    fg.cex=0.75, 
                    bg.cex=0.2, 
                    bg.alpha=0.5, 
                    ncol=ncol, 
                    show.legend="none", 
                    label.center=T,
                    label.cex=6 ,
                    label.repel=T,
                    label.top=6, 
                    raster=T, 
                    dpi=400,
                    combine.plots=T,
                    plot.ccf = c("VMH", "ARH", "DMH", "TU", "MEA"),
                    # ccf.column = "CCF_level2",
                    ccf.column = "plot_level2"
      )
      dev.off()
    } 
  
}


############
## plot ROI colors
############

rois <- merfish.anno %>%
  filter(section %in% sections) %>%
  group_by(plot_level2) %>% 
  summarise(n=n()) %>%
  arrange(desc(n)) %>% 
  na.omit() %>%
  filter(n>20) %>%
  #pull(plot_level1)
  pull(plot_level2)

tmp.cols <- setNames(varibow(length(rois)),rois)

plot.ccf = rois
select.cells = merfish.anno %>% pull(cell_id)


N= length(sections)
nrow = 1
ncol = round(N/nrow)
ht = nrow*3
wt = ncol*(3/1.25)

fg.cells=select.cells

if(length(sections) > 0){
  pdf(file.path(outdir,paste0("sc.merfish.ROI.pf2.pdf")),height=ht,width=wt)
  #png(file.path(outdir,paste0(sts,".merfish.png")),height=ht*100,width=wt*100)
  plot_sections(merfish.anno, 
                meta.f="plot_level2",
                # meta.f="plot_fig_level2",
                meta.col=tmp.cols, 
                select.cells=fg.cells, 
                sections=sections, 
                coord.to.use = "global",
                negative.y = F,
                frac.overlap = 0.05,
                #plot.option = "right",
                plot.option = "crop",
                frac.crop = c(0.5,0.2,0.6,0),
                #bg.color="gray85",
                fg.alpha=1, 
                fg.cex=0.1, 
                bg.cex=0.01, 
                bg.alpha=0.25, 
                ncol=ncol, 
                show.legend="none", 
                label.center=T,
                label.cex=3 ,
                label.repel=T,
                label.top=6, 
                raster=T, 
                dpi=400,
                combine.plots=T,
                plot.ccf = c("VMH", "ARH", "DMH", "TU", "MEA"),
                # ccf.column = "CCF_level2",
                ccf.column = "plot_level2"
  )
  dev.off()
  
  
} 

