# HY_EA_Rev_Fig_S5-6.R
# Extended Data Fig. 5a and Supplementary Fig. 1: cell-type composition of CCF structures (tables for the plots).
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
# (a gist was sourced here; its functions are not used by this script, and addSmallLegend is defined below)

addSmallLegend <- function(myPlot, pointSize = 0.75, textSize = 6, spaceLegend = 0.5, ncol=1) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize)),
           fill=guide_legend(ncol=ncol)) +
    theme(legend.title = element_text(size = textSize), 
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

plot.df <- cl.df.HY_EA[,c(4:12,26)] %>% group_by(supertype_label, supertype_id, supertype_id_label, subclass_id, subclass_label,subclass_id_label) %>% 
  summarise(nr_clus = n()) %>% arrange(supertype_id)
plot.df$subclass_id_label <- factor(plot.df$subclass_id_label, levels=sclass.df$subclass_id_label)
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

mean_coord <- select.merfish %>%
  group_by(supertype_id_label) %>% 
  summarise(mean_x=mean(abs(global_x)),mean_y=abs(mean(global_y)),mean_z=mean(global_z))
write.csv(mean_coord, file = file.path(getwd(),"mean_coord.csv"))

num_cl.ccf <- matrix(0,nrow = length(roi.label), ncol = nrow(st.df.HY_EA))
rownames(num_cl.ccf) <- roi.label
colnames(num_cl.ccf) <- st.df.HY_EA$supertype_id_label
for (i in 1:length(roi.label)) {
  for (j in 1:nrow(st.df.HY_EA)) {
    sec <- select.merfish %>%
      filter(supertype_id_label %in% st.df.HY_EA$supertype_id_label[j]) %>%
      filter(structure_acronym_adj %in% roi.label[i]) %>%
      pull(cell_id)
    num_cl.ccf[i,j] <- length(sec)
  }
}

norm_cl.ccf = num_cl.ccf
for (i in 1:ncol(num_cl.ccf)) {
  norm_cl.ccf[,i] = norm_cl.ccf[,i]/colSums(num_cl.ccf)[i]*100  
}

norm_cl.st = num_cl.ccf
for (i in 1:nrow(norm_cl.st)) {
  norm_cl.st[i,] = norm_cl.st[i,]/rowSums(norm_cl.st)[i]*100  
}

write.csv(norm_cl.ccf, file = file.path(getwd(),"norm_cl.ccf_st.csv"))
write.csv(norm_cl.st, file = file.path(getwd(),"norm_cl.st.csv"))
