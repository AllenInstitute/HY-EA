# HY_EA_Rev_Fig_S16_v3.R
# Extended Data Fig. 13: inputs of the non-neuronal activity-score tests (13a; cell-type
#   tables and corrected metadata) and non-neuronal clusters on MERFISH sections (13b-e).
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
# Run R/final_revision/Step_0_Initialization.R first, including its MERFISH lines after
# line 105: it sets fpath_out_new, fpath_out, fpath_WB, fpath_R and the taxonomy and
# MERFISH tables used here. Labels (rf_AIT21_*) come from HY_EA.AIT21_all.rda, saved by
# R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R.
# Scripts are section-based / run interactively and share a workspace; see README.

cl.df.NN <- cl.df %>% filter(class_id %in% select.class.NN)
select.sc <- unique(cl.df.NN$subclass_id)
select.st <- unique(cl.df.NN$supertype_id)
sc.df.NN <- sclass.df %>% filter(subclass_id %in% select.sc)
st.df.NN <- sup.df %>% filter(supertype_id %in% select.st)

dat.name = "F"
# dat.name = "all"
# NOTE: Step_2 saves this object as NN_F.HY_EA.rda (no "_F" suffix); rename the file or edit the line.
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN_F.HY_EA_",dat.name,".rda"))
# write.csv(NN_F.HY_EA@meta.data, file = paste0(fpath_out_new,"/Data/csv/meta_NN_F.HY_EA.csv"))

################################################################################################################
# Find filtered subclasses/supertypes (once). Writes sc.df.act.NN_HANN.csv and st.df.act.NN_HANN.csv,
# read by Matlab/final_revision/run_AS_activity_NN.m and Step_6 (non-neuronal branch).
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN_F.HY_EA_",dat.name,".rda"))

OUT_dir = paste0(fpath_out_new, "/Data/csv/cell_type_info/NN_",dat.name)
if(!file.exists(OUT_dir)) dir.create(OUT_dir)
cl.type <- c('HANN','knn','rf'); m <- 1
tmp_res_sc <- paste0(cl.type[m], "_AIT21_subclass_id")
tmp_res_st <- paste0(cl.type[m], "_AIT21_supertype_id")

thr_nCell_sc <- 20; thr_nCell_st <- 10
# BOI <- Behav.levels[1:10]
BOI <- Behav.levels

md <- NN_F.HY_EA@meta.data

# Cell counts: rows = every subclass in sc.df.NN, columns = BOI conditions
nCell <- table(factor(md[[tmp_res_sc]], levels = unique(select.sc)),
               factor(md$Exp_condition_F, levels = BOI))

# Keep subclasses with >= thr_nCell_sc cells in every BOI condition
good.sc <- rownames(nCell)[rowSums(nCell < thr_nCell_sc) == 0]

sc.df.act.NN <- sc.df.NN %>% filter(subclass_id %in% good.sc)
write.csv(sc.df.act.NN, file = paste0(OUT_dir,"/","sc.df.act.NN_", cl.type[m], ".csv"))

st.id <- character(0)
for (sc in sc.df.act.NN$subclass_id) {
  md.sc <- md[md[[tmp_res_sc]] %in% sc, , drop = FALSE]
  nCell <- table(as.character(md.sc[[tmp_res_st]]),
                 factor(md.sc$Exp_condition_F, levels = BOI))
  st.id <- c(st.id, rownames(nCell)[rowSums(nCell < thr_nCell_st) == 0])
}

st.df.act.NN <- st.df.NN %>% filter(supertype_id %in% st.id)
write.csv(st.df.act.NN, file = paste0(OUT_dir,"/","st.df.act.NN_", cl.type[m], ".csv"))

####################################################################################
# sample metadata correction (Maternal_Aggression) - NN; the same correction as Step_4 for neurons.
# Overwrites NN_F.HY_EA_F.rda and writes meta_NN_F.HY_EA_F.csv (read by run_AS_activity_NN.m).
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN_F.HY_EA_",dat.name,".rda"))
meta <- NN_F.HY_EA@meta.data

table(meta$roi_d[meta$Exp_condition_F == "Maternal_Aggression"])
tmp_load <- c("1950_A01","1950_B01","1950_C01","1950_D01",
              "3676_C06","3681_A01","3681_B01","3681_C01",
              "3683_D03","3683_E03","3683_F03","3685_A05")
tmp_roi = matrix(NA,nrow=2,ncol=length(tmp_load));
colnames(tmp_roi) = tmp_load;
for (i in 1:length(tmp_load)) {
  tmp_roi[1,i] = unique(meta$roi[meta$load_name == tmp_load[i]])
  tmp_roi[2,i] = unique(meta$roi_d[meta$load_name == tmp_load[i]])
}
# View(tmp_roi)

meta$roi[meta$load_name == tmp_load[2]] = roi.levels[2]
meta$roi_d[meta$load_name == tmp_load[2]] = roi_d.levels[2]
meta$roi[meta$load_name == tmp_load[3]] = roi.levels[3]
meta$roi_d[meta$load_name == tmp_load[3]] = roi_d.levels[3]
table(meta$roi_d[meta$Exp_condition_F == "Maternal_Aggression"])

NN_F.HY_EA@meta.data <- meta
save(NN_F.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN_F.HY_EA_",dat.name,".rda"))
write.csv(NN_F.HY_EA@meta.data, file = paste0(fpath_out_new,"/Data/csv/meta_NN_F.HY_EA_",dat.name,".csv"))

################################################################################################################
# MERFISH plots (for the panels b-e)
library(ggfun)
library(matrixStats)
library(hrbrthemes)
library(viridis)

library(ggraph)
library(igraph)
#theme_set(theme_void())
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)

library(paletteer)

setwd(paste0(fpath_out_new,"/Fig_S16"))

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
source(file.path(fpath_bigcat, "merfish_plot.R"))
source(file.path(fpath_bigcat, "reduceDimension_plot.R"))
source(file.path(fpath_bigcat, "merfish_plot_outline.R"))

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
## cell-type plot (cluster)
##############################
ind_COI <- 4
ind_roi_d <- 2

list.COI <- list(c(5246,5249),c(5225,5257),c(5297),c(5284:5287),c(5293,5294))
SOI <- list(c("1199651069","1199651066","1199651048","1199651042"),
            c("1199651072","1199651066","1199651048","1199651042"),
            c("1199651072","1199651066","1199651048","1199651042"),
            c("1199651072","1199651066","1199651048","1199651042"),
            c("1199651072","1199651066","1199651048","1199651042"))
frac.crop = list(rbind(c(0.44,0.48,0.75,0),c(0.25,0.25,0.5,0),c(0.45,0.48,0.75,0),c(0.44,0.49,0.75,0)),
                 rbind(c(0.25,0.25,0.4,0),c(0.45,0.45,0.68,0.03),c(0.45,0.48,0.75,0),c(0.55,0.1,0.5,0)),
                 rbind(c(0.25,0.25,0.4,0),c(0.25,0.25,0.5,0),c(0.3,0.3,0.7,0),c(0.44,0.49,0.75,0)),
                 rbind(c(0.25,0.25,0.4,0),c(0.38,0.39,0.51,0),c(0.45,0.48,0.75,0),c(0.44,0.49,0.75,0)),
                 rbind(c(0.25,0.25,0.6,0),c(0.25,0.25,0.65,0),c(0.3,0.3,0.7,0),c(0.25,0.3,0.7,0)))
select.cl <- list.COI[[ind_COI]]
sections <- SOI[[ind_COI]][ind_roi_d]

select.cells = merfish.anno %>% filter(cluster_id %in% select.cl) %>% pull(cell_id)

pdf_fname <- paste0("MERFISH.ccf.ROI-",ind_roi_d,".cluster_",ind_COI,".pdf")

tmp.cl.color = cl.color
tmp.cl.color[!names(cl.color) %in% select.cl]= "gray85"

fg.cells=select.cells
outpath = file.path(getwd(), "MERFISH")
if(!file.exists(outpath)) dir.create(outpath)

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
                frac.crop = frac.crop[[ind_COI]][ind_roi_d,],
                bg.color="gray85",
                fg.alpha=1, 
                fg.cex=1, 
                bg.cex=0.5, 
                bg.alpha=0.6, 
                ncol=1, 
                show.legend="none", 
                label.center=T,
                label.cex=6,
                label.repel=T,
                label.top=6, 
                raster=T, 
                dpi=400,
                combine.plots=T,
                # plot.ccf = roi.ccf[[ind_roi_d]],
                plot.ccf = NULL,
                # ccf.column = "CCF_level2",
                ccf.column = "plot_level2"
  )
  dev.off()
}

# cell-type plot(subclass)
select.subclass = select.sc.HY_EA
tmp.color = sc.color
tmp.color[!names(sc.color) %in% select.subclass]= "gray85"

select.merfish = merfish.anno %>%
  filter(subclass_id %in% select.subclass) %>%
  filter(section %in% sections)
fg.cells = select.merfish %>% pull(cell_id)

pdf_fname <- paste0("MERFISH.ccf.ROI-",ind_roi_d,".cluster_",ind_COI,"_sc.pdf")
pdf(file.path(outpath,pdf_fname),height=4,width=3)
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
              frac.crop = frac.crop[[ind_COI]][ind_roi_d,],
              bg.color="gray85",
              fg.alpha=1,
              fg.cex=0.9,
              bg.cex=0.7,
              bg.alpha=0.7,
              ncol=1,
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



