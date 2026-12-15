# HY_EA_Rev_Fig_S22.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# This version read the labels from pred_df.csv of an earlier scVI run (HYEA_v4). The final
# river plots use the Step_4 RF labels: R/HY_EA_Rev_Fig_S22_v2.R.
# Extended Data Fig. 18a-c, right panels: river plots mapping published sexually dimorphic cell types onto reference clusters.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(viridis)
library(patchwork)
library(hrbrthemes)
library(circlize)
library(networkD3)

pred.df <- read.csv("path/to/pred_df.csv")
info.source = read.csv("info_source.csv")

BOI_all = c("Kim_VMH_2019_10x_HY_EA","Liu_VMH_2019_HY_EA","Knoedler_VMH_2022_HY_EA",
            "Knoedler_POA_2022_HY_EA","Knoedler_BNST_2022_HY_EA","Knoedler_MeA_2022_HY_EA")
BOI = BOI_all
COI = info.source$cl

BOI = BOI_all[1:2]
BOI = BOI_all[3]
BOI = BOI_all[4]
# COI = c("21_POA","27_POA","28_POA")
# COI = c("13_POA","19_POA","22_POA","24_POA","36_POA")
BOI = BOI_all[5]

pred.source = pred.df %>% filter(Author_CellType %in% COI) %>%
  filter(batch %in% BOI) %>%
  mutate(AIT21_rf_cl=as.character(AIT21_rf_cluster_pred)) %>%
  left_join(clus.df[,c("cluster_label", "cluster_id","cl")], by=c("AIT21_rf_cl"="cl")) %>%
  select(Author_CellType,cluster_id,cluster_label)

cl.target.all = sort(unique(pred.source$cluster_id))
mat.prob = matrix(0, nrow = length(cl.target.all), ncol = length(COI))
mat.prob = as.data.frame(mat.prob)
rownames(mat.prob) = cl.target.all
colnames(mat.prob) = COI
sdx.source = match(pred.source$Author_CellType,COI)
sdx.target = match(pred.source$cluster_id,cl.target.all)

for (i in 1:length(COI)) {
  num_source = length(which(sdx.source == i))
  for (j in 1:length(cl.target.all)) {
    ind = which(sdx.source == i & sdx.target == j)
    mat.prob[j,i] = length(ind)/num_source*100
  }
}
  
data_long <- mat.prob %>%
  rownames_to_column %>%
  gather(key = 'key', value = 'value', -rowname) %>%
  filter(value > 5)
colnames(data_long) <- c("source", "target", "value")
data_long$target <- paste(data_long$target, " ", sep="")

nodes <- data.frame(name=c(as.character(data_long$source), as.character(data_long$target)) %>% unique())
data_long$IDsource=match(data_long$source, nodes$name)-1
data_long$IDtarget=match(data_long$target, nodes$name)-1

# Make the Network
sankeyNetwork(Links = data_long, Nodes = nodes,
              Source = "IDsource", Target = "IDtarget",
              Value = "value", NodeID = "name",
              sinksRight=FALSE, nodeWidth=40, fontSize=13, nodePadding=20)

