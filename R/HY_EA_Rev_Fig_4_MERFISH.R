# HY_EA_Rev_Fig_4_MERFISH.R
# Figure 4: sex-dominant cell types - forebrain MERFISH (per sex).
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
#####################

############
## For Brain1/2 
############
###==================
setnames(merfish.anno.M,
         c("CDM_class_name","CDM_subclass_name","CDM_supertype_name","CDM_cluster_name"),
         c("class_id_label","subclass_id_label","supertype_id_label","cluster_id_label"))
setnames(merfish.anno.F,
         c("CDM_class_name","CDM_subclass_name","CDM_supertype_name","CDM_cluster_name"),
         c("class_id_label","subclass_id_label","supertype_id_label","cluster_id_label"))

MOI <- c("class_id_label","subclass_id_label","supertype_id_label","cluster_id_label",
         "center_x","center_y","section","global_x","global_y","global_z","section")

merfish.anno <- merfish.anno.M[,MOI]
fname_m <- "MERFISH.M"
SOI <- c("1198980068","1198980071","1198980123","1198980131","1198980137")
frac.crop = list(c(0.37,0.35,0.5,0.05),c(0.37,0.35,0.5,0.05),c(0.2,0.52,0.6,0),
                 c(0.49,0.2,0.6,0),c(0.35,0.35,0.6,0))

merfish.anno <- merfish.anno.F[,MOI]
fname_m <- "MERFISH.F"
SOI <- c("1198980548","1198980544","1198980499","1198980496","1198980484")
frac.crop = list(c(0.35,0.37,0.52,0),c(0.35,0.37,0.52,0),c(0.35,0.38,0.6,0),
                 c(0.49,0.21,0.6,0),c(0.35,0.38,0.6,0))

merfish.anno$cell_id = rownames(merfish.anno)
colnames(merfish.anno) <- gsub("3D", "", colnames(merfish.anno))

merfish.anno <- merfish.anno %>% left_join(class.df[,c("class_id_label", "class_id")]) %>% 
  left_join(sclass.df[,c("subclass_id_label", "subclass_id")]) %>% 
  left_join(sup.df[,c("supertype_id_label", "supertype_id")]) %>% 
  left_join(clus.df[,c("cluster_label", "cluster_id")], by=c("cluster_id_label"="cluster_label"))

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

############
## sex-dominant cluster plot
############
# select.cl <- select.cl.HY_EA.M
# fname_sex <- "sex.M"
select.cl <- select.cl.HY_EA.F
fname_sex <- "sex.F"

ind_plot <- 3
sections <- SOI[ind_plot]

COI.cl.df <- cl.df %>% filter(cluster_id %in% select.cl)
pdf_fname <- paste0(fname_sex,".cl.",fname_m,".",sections,".pdf")

tmp.cl.color = cl.color
tmp.cl.color[!names(cl.color) %in% select.cl]= "gray85"

select.merfish = merfish.anno %>% 
  filter(cluster_id %in% select.cl)
fg.cells = select.merfish %>% pull(cell_id)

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
# ht = nrow*3
# wt = ncol*(3/1.25)
ht = nrow*2
wt = ncol*(2/1.25)

outpath = file.path(getwd(), "MERFISH")
pdf(file.path(outpath,pdf_fname),height=1.5*ht,width=1.5*wt)
plot_sections(merfish.anno, 
              meta.f="cluster_id",
              meta.col=tmp.cl.color,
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
              bg.cex=0.5, 
              bg.alpha=0.5, 
              ncol=ncol, 
              show.legend="none", 
              label.center=F,
              label.cex=4,
              label.repel=F,
              label.top=4, 
              raster=F, 
              dpi=400,
              combine.plots=F,
              plot.ccf = NULL,
)
dev.off()

############
## class plot in a given section
############
select.class = select.class.HY_EA
tmp.color = class.color
tmp.color[!names(class.color) %in% select.class]= "gray85"

select.merfish = merfish.anno %>% 
  filter(class_id %in% select.class)
fg.cells = select.merfish %>% pull(cell_id)

pdf_fname <- paste0(fname_m,".",sections,".HY_EA_class.pdf")

pdf(file.path(outpath,pdf_fname),height=1.5*ht,width=1.5*wt)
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
              bg.cex=0.5, 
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
)
dev.off()














## cell-type plot(cluster)

# ind_plot <- 2
# ind_beh <- 1
sections <- SOI[ind_plot]
# sections <- stringr::str_split(sections, " ")[[1]]
# sections <- sections[sections != ""]

ind_COI = which(cl.color.AC[,ind_beh+2] != "#d3d3d3")
COI.cl.df <- cl.df %>% filter(cluster_id %in% cl.color.AC$cluster_id[ind_COI])
# COI.cl.df <- cl.df %>% filter(cluster_id %in% cl.color.AC$cluster_id)
pdf_fname <- paste0("AC.cl.df.MERFISH.",sections,".",beh_name[ind_beh],".pdf")

select.cl <- COI.cl.df %>% pull(cluster_id)

select.merfish = merfish.anno %>% 
  # filter(CCF_level1 %in% c("HY","sAMY","PAL")) %>%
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
# pdf(file.path(outpath,paste0("AC.st.MERFISH.",sections,"_",ind_SOI[ind_plot],".",beh_name[ind_beh],".pdf")),height=ht,width=wt)
# pdf(file.path(outpath,paste0("AC.cl.MERFISH.",sections,"_",ind_SOI[ind_plot],".",beh_name[ind_beh],".pdf")),height=ht,width=wt)
# png(file.path(outpath,paste0("AC.MERFISH.",sections,"_",ind_SOI[ind_plot],".",beh_name[ind_beh],".png")),height=ht*100,width=wt*100)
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
              bg.cex=0.5, 
              bg.alpha=0.5, 
              ncol=ncol, 
              show.legend="none", 
              label.center=T,
              label.cex=4,
              label.repel=T,
              label.top=4, 
              raster=T, 
              dpi=400,
              combine.plots=F,
              # plot.ccf = NULL,
              plot.ccf = c("PMd-PMv", "VMH", "ARH", "DMH", "TU", "MEA", "CEA", "PVH", "AHN-ASO",
                           "RCH", "SCH", "MPN", "AVPV"),
              # ccf.column = "CCF_level2",
              ccf.column = "plot_level2"
)
dev.off()
# }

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

