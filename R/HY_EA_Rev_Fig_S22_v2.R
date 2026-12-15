# HY_EA_Rev_Fig_S22_v2.R
# Extended Data Fig. 18a-c, right panels: river plots mapping published sexually dimorphic
#   cell types onto RF-transferred reference clusters.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
# Run R/final_revision/Step_0_Initialization.R first, including its MERFISH lines after
# line 105: it sets fpath_out_new, fpath_out, fpath_WB, fpath_R and the taxonomy and
# MERFISH tables used here. Labels (rf_AIT21_*) come from HY_EA.AIT21_all.rda, saved by
# R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R.
# Scripts are section-based / run interactively and share a workspace; see README.

library(viridis)
library(patchwork)
library(hrbrthemes)
library(circlize)
library(networkD3)

setwd(paste0(fpath_out_new,"/Fig_S22"))
dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "all"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
fname.scVI = paste0("HY_EA.AIT21_",fname_post)
load(paste0(fpath_out_new,"/Analysis/scVI/",fname.scVI,"/HY_EA.AIT21_all.rda"))
meta <- HY_EA.AIT21_all@meta.data

# ColourScal ='d3.scaleOrdinal() .range(["#FDE725FF","#B4DE2CFF","#6DCD59FF","#35B779FF","#26828EFF","#31688EFF","#3E4A89FF","#482878FF","#440154FF"])'
info.source = read.csv(file = "info_source.csv")   # published cell types per panel (column cl)

ind_DOI <- 4   # NOTE: panel 1-5 (DOI.all); the river plots were exported by hand from the htmlwidget viewer
DOI.all = list(c("Kim_VMH_2019","Liu_VMH_2021"),c("Knoedler_VMH_2022"),
               c("Knoedler_POA_2022"),c("Knoedler_BNST_2022"),c("Knoedler_MeA_2022"))
tmp = info.source$cl
COI.all = list(tmp[1:5],tmp[6:9],tmp[10:12],tmp[13],tmp[14])
DOI = DOI.all[[ind_DOI]]
COI = COI.all[[ind_DOI]]

temp.meta = meta %>% filter(Dataset %in% DOI) %>%
  filter(Author_CellType %in% COI) %>%
  mutate(cluster_id=rf_AIT21_cluster_id) %>%
  left_join(clus.df[,c("cluster_label", "cluster_id")]) %>%
  select(Author_CellType,cluster_id,cluster_label)

cl.target.all = sort(unique(temp.meta$cluster_id))
mat.prob = matrix(0, nrow = length(cl.target.all), ncol = length(COI))
mat.prob = as.data.frame(mat.prob)
rownames(mat.prob) = cl.target.all
colnames(mat.prob) = COI
sdx.source = match(temp.meta$Author_CellType,COI)
sdx.target = match(temp.meta$cluster_id,cl.target.all)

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
# pdf(paste0("sankey_",fname.all[ind_DOI],".pdf"),height=8.5,width=11)
sankeyNetwork(Links = data_long, Nodes = nodes,
              Source = "IDsource", Target = "IDtarget",
              Value = "value", NodeID = "name",
              sinksRight=FALSE, nodeWidth=40, fontSize=13, nodePadding=20)
# dev.off()

# URL <- "https://cdn.rawgit.com/christophergandrud/networkD3/master/JSONdata/energy.json"
# Energy <- jsonlite::fromJSON(URL)
# sankeyNetwork(Links = Energy$links, Nodes = Energy$nodes, Source = "source",
#               Target = "target", Value = "value", NodeID = "name",
#               units = "TWh", fontSize = 12, nodeWidth = 30)
