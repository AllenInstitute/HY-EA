# HY_EA_Rev_Fig_S8.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# This version read the labels from pred_df.csv of an earlier scVI run (HYEA_v4). The final
# figure uses the Step_4 RF labels: R/HY_EA_Rev_Fig_S8_v3.R.
# Supplementary Fig. 2: subclass composition of CCF structures and comparison with external datasets.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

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

#==============================================================================
# Load the data & additional functions

load("comb.dat.rda")
load("cl.group.rda")

source("group_dot_plot_legend.R")
source("modified_add_group_xpos.R")
source("plot_constellation.R")
source("umap.R")
devtools::source_gist("https://gist.github.com/cvanvelt/e0e48336f01c49aa616aaab4abf997d8")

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

pdf(file.path(getwd(),"subclass_label.pdf"),height=1,width=10)
l2plot
dev.off()

####################################################################################
# Anatomical heatmap
library(ComplexHeatmap)
library(circlize)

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
num_ROI <- as.matrix(num_ROI)    
sdx = match(roi.label,rownames(num_ROI))
num_ROI <- num_ROI[sdx,1]
View(num_ROI)

mean_coord <- select.merfish %>%
  group_by(subclass_id_label) %>% 
  summarise(mean_x=mean(abs(global_x)),mean_y=mean(global_y),mean_z=mean(global_z))
view(mean_coord)
write.csv(mean_coord, file = file.path(getwd(),"mean_coord.csv"))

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
View(num_cl.ccf)

norm_cl.ccf = num_cl.ccf
for (i in 1:ncol(num_cl.ccf)) {
  norm_cl.ccf[,i] = norm_cl.ccf[,i]/colSums(num_cl.ccf)[i]*100  
}
# view(norm_cl.ccf)
# hist(norm_cl.ccf[norm_cl.ccf>0],breaks = 50)

write.csv(norm_cl.ccf, file = file.path(getwd(),"norm_cl.ccf.csv"))

col_fun = colorRamp2(c(0,60), c("white", "red"))
# col_fun(seq(0, 30))
# Heatmap(prop_cl.act, name = "mat", col = col_fun)
pdf(file.path(getwd(),"Heatmap_norm_cl.ccf.pdf"),height=8,width=12)
Heatmap(norm_cl.ccf, name = "mat", col = col_fun, row_names_side = "left",
        cluster_rows = FALSE, cluster_columns = FALSE)
dev.off()

####################################################################################
# confusion matrix - subclass (pre)
pred.df <- read.csv("path/to/pred_df.csv")

# 0-HypoMap
hypoMap <- readRDS("path/to/HypoMap.rds")
table(hypoMap$Dataset)
COI <- 'Author_CellType'
fname.HypoMap <- c("Dowsett10xnuc","Flynn10x","CampbellDropseq","ChenDropseq",
                   "Moffit10x","Rupp10x")
bad.cl <- list(c("C0-Slc32a1/Gad1","C23-Pmch/Sst"),
               c("Astrocytes_10","Pericytes_14","Tanycytes_12"),
               c("unassigned(1)","unassigned(2)","NA"),
               c("zothers","Astro","Ependy","Epith1","Macro","Micro","Tany"),
               c("i1:Gaba","i7:Gaba"),
               c("M22.Arx","M23.Sim1|Pou3f2"))
fwidth.HypoMap <- c(12,5,8,8,12,8)
fheight_st.HypoMap <- c(15,15,10,15,20,20)
fheight_cl.HypoMap <- c(48,30,20,30,48,40)

i<-3 #varing from 1 to 6
hypoMap <- SetIdent(hypoMap, value = "Dataset")  
temp.data <- subset(hypoMap, idents = fname.HypoMap[i])
fname <- paste0("HypoMap_",fname.HypoMap[i])
fwidth = fwidth.HypoMap[i]
fheight_r_st = fheight_st.HypoMap[i]
fheight_r_cl = fheight_cl.HypoMap[i]
# ind_cell <- which(temp.data$Author_Class == "Neurons")
Idents(temp.data) <- COI
sdx = match(temp.data@active.ident,bad.cl[[i]])
temp.data <- temp.data[,is.na(sdx)==TRUE]

# 1-Kim_2019 (Male VMH)
fname <- c("Kim_VMH_2019")
batch <- paste0(fname,"_10x_HY_EA")
fwidth = 8
COI <- 'Author_CellType'
fheight_r <- 15

# 2-Liu_2021 (Female VMH)
fname <- c("Liu_VMH_2021")
batch <- paste0(fname,"_HY_EA")
fwidth = 8
COI <- 'Author_CellType'
fheight_r <- 15

# 3-Affinati10x_2021 (GSE172204)
fname <- c("Affinati10x_2021")
batch <- paste0(fname,"_HY_EA")
Idents(temp.data) <- "Cell_type"
temp.data <- subset(temp.data, idents = "Neuron")
fwidth = 8
COI <- 'VMH_cluster'
fheight_r_st <- 10
fheight_r_cl <- 20

# 4-Welch_BNST_2019
fname <- c("Welch_BNST_2019")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 25
fheight_r_cl <- 45

# 5-Knoedler_BNST_2022
fname <- c("Knoedler_BNST_2022")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 15
fheight_r_cl <- 35

# 6-Knoedler_MeA_2022
fname <- c("Knoedler_MeA_2022")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 20
fheight_r_cl <- 40

# 7-Knoedler_POA_2022
fname <- c("Knoedler_POA_2022")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 20
fheight_r_cl <- 40

# 8-Knoedler_VMH_2022
fname <- c("Knoedler_VMH_2022")
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 8
COI <- 'Author_CellType'
fheight_r_st <- 10
fheight_r_cl <- 20

# 9-Chen_2019 (MeA)
fname <- "Chen_MeA_2019"
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 6
COI <- 'Author_CellType'
fheight_r_st <- 15
fheight_r_cl <- 30
Idents(temp.data) <- COI
sdx = match(temp.data@active.ident,c("01_Chen_MeA","10_Chen_MeA"))
temp.data <- temp.data[,is.na(sdx)==TRUE]

# 10-Xu_2020 (PVN)
fname <- "Xu_PVN_2020"
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 6
COI <- 'Author_CellType'
fheight_r_st <- 5
fheight_r_cl <- 10

# 11-O'Leary_2022 (CEA)
fname <- "OLeary_CEA_2022"
batch <- paste0(fname,"_HY_EA")
temp.data <- readRDS(paste0("RData/",fname,".rds"))
fwidth = 4
COI <- 'Author_CellType'
fheight_r_st <- 5
fheight_r_cl <- 10

# 12-Hrvatin_2020 (Preoptic)
fname <- "Hrvatin_Preoptic_2020"
batch <- paste0(fname,"_HY_EA")
fwidth = 8
COI <- 'Author_CellType'
fheight_r <- 20

#####################################################################################
# confusion matrix 
fname <- c("Chen_MeA_2019","Knoedler_MeA_2022","Welch_BNST_2019","Knoedler_BNST_2022","OLeary_CEA_2022",
           "Moffit10x","Knoedler_POA_2022","Hrvatin_Preoptic_2020","wenDropseq","Wen10x","Morris10x",
           "RossiDropseq","Mickelsen10x","CampbellDropseq","Dowsett10xnuc","Rupp10x",
           "Kim_VMH_2019","Liu_VMH_2021","Affinati10x_2021","Knoedler_VMH_2022","Xu_PVN_2020","Flynn10x",
           "ChenDropseq","KimDev10x","RomanovDev10x","Mousebrainorg10x","LeeDropseq")
fname_new <- c("Chen_MEA_2019","Knoedler_MEA_2022","Welch_BST_2019","Knoedler_BST_2022",
               "OLeary_CEA_2022","Moffit_POA_2018","Knoedler_POA_2022","Hrvatin_POA_2020",
               "Wen_SCH_2020_Dropseq","Wen_SCH_2020_10x","Morris_SCH_2021",
               "Rossi_LH_2019","Mickelsen_LH_2019","Campbell_ARH_2017","Dowsett_HY_2021","Rupp_ARH_DMH_VMH_2023",
               "Kim_VMH_2019","Liu_VMH_2021","Affinati_VMH_2021","Knoedler_VMH_2022","Xu_PVH_2020","Flynn_MBO_2020",
               "Chen_HY_2017","Zeisel_HY_2018","Lee_HY_2019","Kim_HY_Dev_2020","Romanov_HY_Dev_2020")

list.ref.cl <- vector(mode = "list", length = length(fname))
list.query.cl = list.ref.cl; list.cell_id = list.ref.cl

for (i in 1:length(fname)) {
  # i<-3
  temp.data <- readRDS(paste0(fpath_scVI,"/RData/filtered/",fname[i],".rds"))
  sdx <- match(temp.data$WB_cluster_id,select.cl.HY_EA, nomatch = 0)
  ind_cell = which(sdx > 0)
  temp.data <- temp.data[,ind_cell]
  
  all.cells <- colnames(temp.data@assays$RNA@counts)
  sdx = match(all.cells,pred.df$X)
  temp.data$rf_AIT21 <- pred.df$rf_AIT21[sdx]
  temp.data$Dataset_new <- fname_new[i]
  
  list.ref.cl[[i]] = temp.data$rf_AIT21
  # list.query.cl[[i]] = paste0(sprintf('%02d',i),"_",temp.data$Dataset)
  list.query.cl[[i]] = paste0(sprintf('%02d',i),"_",temp.data$Dataset_new)
  list.cell_id[[i]] = Cells(temp.data)
}

ref.cl <- unlist(list.ref.cl)
fname.ref <- "rf_AIT21"

query.cl <- as.factor(unlist(list.query.cl))
names(query.cl) = names(ref.cl)
ind_cell = which(query.cl != "")
ref.cl = ref.cl[ind_cell]
query.cl = query.cl[ind_cell]
# table(query.cl)

ref.level='subclass'
ref.cl.df = cl.df.HY_EA

id_str = paste0(ref.level, "_id")
label_str = paste0(ref.level, "_label")
id_label_str = paste0(ref.level, "_id_label")

ref.cl.df = as.data.frame(ref.cl.df)
new.ref.cl = ref.cl.df[match(ref.cl, ref.cl.df$cl), id_str]
names(new.ref.cl) = names(ref.cl)

cl.df = data.frame(cl=ref.cl.df[, id_str],
                   cluster_label = ref.cl.df[, id_label_str])
cl.df = unique(cl.df)
rownames(cl.df) = cl.df$cl
cm <- compare_annotate(query.cl, new.ref.cl, cl.df, 
                       rename=F, reorder=F, do.droplevels = FALSE)
library(RColorBrewer)
cm$g + ggplot2::geom_point(ggplot2::aes(size = Freq, color = jaccard)) +
  scale_color_gradient(low = "yellow", high = "darkblue",limits = c(0,0.4),oob = scales::squish)
  
ggsave(cm$g + scale_color_gradient(low = "yellow", high = "darkblue",limits = c(0,0.4),oob = scales::squish),
       file=paste0(fname.ref,"_",ref.level,".pdf"),height=10, width=7)
