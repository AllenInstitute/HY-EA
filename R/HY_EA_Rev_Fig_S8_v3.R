# HY_EA_Rev_Fig_S8_v3.R
# Supplementary Fig. 2: subclass label strip, subclass composition of CCF structures
#   (MERFISH) and confusion matrix of datasets vs. RF-transferred subclasses.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
# Run R/final_revision/Step_0_Initialization.R first, including its MERFISH lines after
# line 105: it sets fpath_out_new, fpath_out, fpath_WB, fpath_R and the taxonomy and
# MERFISH tables used here. Labels (rf_AIT21_*) come from HY_EA.AIT21_all.rda, saved by
# R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R.
# Scripts are section-based / run interactively and share a workspace; see README.

library(matrixStats)
library(ggfun)
library(ggraph)
library(igraph)
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)
library(BoardGames)
library(tidyr)
library(parallel)
library(bigstatsr)
library(BiocNeighbors)
library(sna)
options(stringsAsFactors = FALSE)

setwd(paste0(fpath_out_new,"/Fig_S8"))
dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "all"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
fname.scVI = paste0("HY_EA.AIT21_",fname_post)
load(paste0(fpath_out_new,"/Analysis/scVI/",fname.scVI,"/HY_EA.AIT21_all.rda"))

#==============================================================================
# Load the data & additional functions
load(file.path(fpath_WB,"comb.dat.rda"))
load(paste0(fpath_out,"/Cindy/umap_constellation/","cl.group.rda"))

source(file.path(fpath_R,"group_dot_plot_legend.R"))
source(file.path(fpath_R,"modified_add_group_xpos.R"))
source(file.path(fpath_bigcat, "plot_constellation.R"))
source(file.path(fpath_R,"umap.R"))

addSmallLegend <- function(myPlot, pointSize = 0.75, textSize = 6, spaceLegend = 0.5, ncol=1) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize)),
           fill=guide_legend(ncol=ncol)) +
    theme(legend.title = element_text(size = textSize), 
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

plot.df <- sc.df.HY_EA
cols <- setNames(unique(sclass.df$subclass_color), unique(sclass.df$subclass_id_label))
n_leaves = nrow(plot.df)
plot.df$x <- 1:n_leaves

l2plot <- ggplot(data=plot.df) + 
  geom_tile(aes(x=x, y=1, fill=subclass_id_label)) +
  scale_size(range = c(0.5, 1)) +
  scale_fill_manual(values=cols, name = "Sublass", limits = force) +
  scale_x_continuous(limits = c(-1,n_leaves + 1),
                     expand=c(0,0)) +    theme_void()  +
  ylab("subclass") + 
  theme(axis.title.y = element_text(size=8, hjust=1, vjust=0.5))
l2plot <- addSmallLegend(l2plot,pointSize = 0.5, textSize = 5, spaceLegend = 0.35, ncol=1)

pdf("subclass_label.pdf",height=1,width=10)
l2plot
dev.off()

####################################################################################
# Anatomical heatmap
library(ComplexHeatmap)
library(circlize)

merfish.anno.HY_EA = merfish.anno.ccf %>% 
  filter(class_id_label %in% class.df.HY_EA$class_id_label)

# length(which(merfish.anno.HY_EA$structure_id == 544))
# length(which(merfish.anno.HY_EA$structure_acronym_adj == "MM"))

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
num_ROI <- as.matrix(num_ROI)    
sdx = match(roi.label,rownames(num_ROI))
num_ROI <- num_ROI[sdx,1]
# View(num_ROI)

mean_coord <- select.merfish %>%
  group_by(subclass_id_label) %>% 
  summarise(mean_x=mean(abs(global_x)),mean_y=mean(global_y),mean_z=mean(global_z))
# view(mean_coord)
write.csv(mean_coord, file = "mean_coord.csv")

num_cl.ccf <- matrix(0,nrow = length(roi.label), ncol = nrow(sc.df.HY_EA))
rownames(num_cl.ccf) <- roi.label
colnames(num_cl.ccf) <- sc.df.HY_EA$subclass_id_label
for (i in 1:length(roi.label)) {
  for (j in 1:nrow(sc.df.HY_EA)) {
    sec <- select.merfish %>%
      filter(subclass_id_label %in% sc.df.HY_EA$subclass_id_label[j]) %>%
      filter(structure_acronym_adj %in% roi.label[i]) %>%
      pull(cell_id)
    num_cl.ccf[i,j] <- length(sec)
  }
}
# View(num_cl.ccf)

norm_cl.ccf = num_cl.ccf
for (i in 1:ncol(num_cl.ccf)) {
  norm_cl.ccf[,i] = norm_cl.ccf[,i]/colSums(num_cl.ccf)[i]*100  
}
# view(norm_cl.ccf)
# hist(norm_cl.ccf[norm_cl.ccf>0],breaks = 50)

write.csv(norm_cl.ccf, file = "norm_cl.ccf.csv")

col_fun = colorRamp2(c(0,60), c("white", "red"))
# col_fun(seq(0, 30))
# Heatmap(prop_cl.act, name = "mat", col = col_fun)
pdf("Heatmap_norm_cl.ccf.pdf",height=8,width=12)
Heatmap(norm_cl.ccf, name = "mat", col = col_fun, row_names_side = "left",
        cluster_rows = FALSE, cluster_columns = FALSE)
dev.off()

####################################################################################
# confusion matrix - subclass
dname_s <- c("Chen_MeA_2019","Knoedler_MeA_2022","Welch_BNST_2019","Knoedler_BNST_2022","OLeary_CEA_2022",
             "Moffit10x","Knoedler_POA_2022","Hrvatin_Preoptic_2020","wenDropseq","Wen10x","Morris10x",
             "RossiDropseq","Mickelsen10x","CampbellDropseq","Dowsett10xnuc","Rupp10x",
             "Kim_VMH_2019","Liu_VMH_2021","Affinati10x_2021","Knoedler_VMH_2022","Xu_PVN_2020","Flynn10x",
             "ChenDropseq","Mousebrainorg10x","LeeDropseq","KimDev10x","RomanovDev10x")
dname_s_new <- c("Chen_MEA_2019","Knoedler_MEA_2022","Welch_BST_2019","Knoedler_BST_2022",
               "OLeary_CEA_2022","Moffit_POA_2018","Knoedler_POA_2022","Hrvatin_POA_2020",
               "Wen_SCH_2020_Dropseq","Wen_SCH_2020_10x","Morris_SCH_2021",
               "Rossi_LH_2019","Mickelsen_LH_2019","Campbell_ARH_2017","Dowsett_HY_2021","Rupp_ARH_DMH_VMH_2023",
               "Kim_VMH_2019","Liu_VMH_2021","Affinati_VMH_2021","Knoedler_VMH_2022","Xu_PVH_2020","Flynn_MBO_2020",
               "Chen_HY_2017","Zeisel_HY_2018","Lee_HY_2019","Kim_HY_Dev_2020","Romanov_HY_Dev_2020")
dname_s_new <- paste0(sprintf('%02d',1:length(dname_s)),"_",dname_s_new)

Idents(HY_EA.AIT21_all) <- "Dataset"
HY_EA.AIT21_all@active.ident <- plyr::mapvalues(x = HY_EA.AIT21_all@active.ident, 
                                                from = dname_s, to = dname_s_new)
HY_EA.AIT21_all[["Dataset_new"]] <- Idents(object = HY_EA.AIT21_all)
table(HY_EA.AIT21_all$Dataset); table(HY_EA.AIT21_all$Dataset_new)
Idents(HY_EA.AIT21_all) <- "Dataset_new"

meta <- HY_EA.AIT21_all@meta.data
meta <- meta %>% filter(Dataset %in% dname_s)
meta$Dataset <- factor(meta$Dataset, levels = dname_s)
all.cells <- rownames(meta)

ref.level = "subclass"
refstr <- "rf_AIT21"
ref.cl.df = cl.df.HY_EA

id_str = paste0(ref.level, "_id")
label_str = paste0(ref.level, "_label")
id_label_str = paste0(ref.level, "_id_label")

ref.cl.df = as.data.frame(ref.cl.df)
cl.df_s = data.frame(cl=ref.cl.df[, id_str],
                     cluster_label = ref.cl.df[, id_label_str])
cl.df_s = unique(cl.df_s)
rownames(cl.df_s) = cl.df_s$cl

ref.cl = meta[,paste0(refstr,"_",id_str)]
names(ref.cl) = all.cells
# query.cl = as.factor(meta$Dataset_new)
query.cl = as.factor(meta$Dataset)
names(query.cl) = names(ref.cl)
ind_cell = which(query.cl != "")
ref.cl = ref.cl[ind_cell]
query.cl = query.cl[ind_cell]
# table(query.cl)

cm <- compare_annotate(query.cl, ref.cl, cl.df_s, rename=F, reorder=F, do.droplevels = FALSE)
library(RColorBrewer)
# myPalette <- colorRampPalette(brewer.pal(n=8, name = "Reds"))
# library(viridis)
# myPalette <- colorRampPalette(rev(viridis(8)))
# cm$g + scale_color_gradientn(colors = myPalette(100),limits = c(0,0.4),oob = scales::squish)
cm$g + ggplot2::geom_point(ggplot2::aes(size = Freq, color = jaccard)) +
  scale_color_gradient(low = "yellow", high = "darkblue",limits = c(0,0.4),oob = scales::squish)

ggsave(cm$g + scale_color_gradient(low = "yellow", high = "darkblue",limits = c(0,0.4),oob = scales::squish),
       file=paste0(refstr,"_",ref.level,"_Dataset_new_",fname_post,".pdf"),height=10, width=7)
