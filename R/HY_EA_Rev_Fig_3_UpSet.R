# HY_EA_Rev_Fig_3_UpSet.R
# Figure 3a-b: UpSet plots of activated and inhibited clusters, and heatmaps of their share of each CCF structure.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

# install.packages('UpSetR')
library(UpSetR)

# library(devtools)
# install_github("jokergoo/ComplexHeatmap")
library(ComplexHeatmap)
library(circlize)

setwd(paste0(fpath_out,"/Fig_3"))
outpath = file.path(getwd(), "plots")

ind_beh = c(3,4,6,7,8,10)
# Beh_names = c("Attack.M","Sexual.M","Sexual.F","Predator.Fear","Fasting","Fasting.Refed")
Beh_names = c("Attack_M","Sexual_M","Sexual_F","Predator_Fear","Fasting","Re-fed")
# ind_beh = c(3,4,6,7,8,10,11)
# Beh_names = c("Attack_M","Sexual_M","Sexual_F","Predator_Fear","Fasting","Fasting + Re-fed","Attack_Mom")

tmp <- read.csv("path/to/AC.data.cl.csv", header = TRUE)
cl.data.meta <- tmp[,1:2]
cl.data.AC <- tmp[,ind_beh]
COI.cl.df <- cl.df %>% filter(cluster_id %in% cl.data.meta$cluster_id)

cl.AC.act = matrix(0,nrow=nrow(cl.data.AC),ncol=ncol(cl.data.AC))
cl.AC.inh = matrix(0,nrow=nrow(cl.data.AC),ncol=ncol(cl.data.AC))
for (i in 1:(ncol(cl.data.AC))) {
  cl.AC.act[cl.data.AC[,i]>0,i] <- 1
  cl.AC.inh[cl.data.AC[,i]<0,i] <- 1
}

rownames(cl.AC.act) = cl.data.meta$cluster_id
rownames(cl.AC.inh) = cl.data.meta$cluster_id
colnames(cl.AC.act) = Beh_names
colnames(cl.AC.inh) = Beh_names

# View(cl.AC.act)
# View(cl.AC.inh)

m = make_comb_mat(cl.AC.act)
pdf_fname <- c("UpSet_cl.AC.act.pdf")
ht=4.5
wt=9

m = make_comb_mat(cl.AC.inh)
pdf_fname <- c("UpSet_cl.AC.inh.pdf")
ht=4.5
wt=4

m <- m[comb_degree(m)>0]
pdf(file.path(outpath,pdf_fname),height=ht,width=wt)
UpSet(m, set_order = Beh_names, comb_order = rev(order(comb_size(m))),
      top_annotation = upset_top_annotation(m, add_numbers = TRUE),
      right_annotation = upset_right_annotation(m, add_numbers = TRUE))
dev.off()

##########################################################################################
ind_HY_EA <- match(ccf_anno$CCF_level1,c("HY","PAL","sAMY"),nomatch = 0)
CCF.HY_EA <- ccf_anno$acronym[ind_HY_EA>0]

tmp_CCF_id <- as.numeric(row.names(table(merfish.anno$structure_id)))
tmp_CCF_freq <- as.numeric(table(merfish.anno$structure_id))
CCF_F <- tmp_CCF_id[table(merfish.anno$structure_id)<10000]
hist(tmp_CCF_freq[table(merfish.anno$structure_id)<10000],breaks = 40)

CCF.id <- tmp_CCF_id[table(merfish.anno$structure_id)>1000]
sdx <- match(CCF.id,ccf_anno$structure_id)
CCF.label <- intersect(CCF.HY_EA,ccf_anno$acronym[sdx])

# length(which(merfish.anno$structure_id == 544))
# length(which(merfish.anno$structure_acronym == "ACB"))

# roi.label <- c("ACB","AVPV","AVP","ADP","MPO","MEPO",
#                "LPO","PS","MPN","PVpo","SO","PVH","AHN","SBPV","SCH","RCH","PVi","LHA","PeF","ZI",
#                "PVHd","VMH","TU","ARH","DMH","PH","PMv","TMv","TMd","PVp",
#                "MEA","CEAc","CEAl","CEAm","AAA","BST","SI","MA","NDB")
# roi.label <- c("AVPV","AVP","ADP","MPO","MEPO",
#                "LPO","PS","MPN","PVpo","SO","PVH","AHN","SBPV","SCH","RCH","PVi","LHA","PeF","ZI",
#                "PVHd","VMH","TU","ARH","DMH","PH","PMv","TMv","TMd","PVp",
#                "MEA","CEAc","CEAl","CEAm","BST","SI")
roi.label <- c("HY","AVPV","AVP","ADP","MPO","MEPO",
               "LPO","PS","MPN","PVpo","SO","PVH","AHN","SBPV","SCH","RCH","PVi","LHA","PeF",
               "PVHd","VMH","TU","ARH","DMH","PH","PMv","TMv","TMd","PVp",
               "MEA","CEAc","CEAl","CEAm","BST")

sdx <- match(roi.label,ccf_anno$acronym)
roi.id <- ccf_anno$structure_id[sdx]

# select.merfish = merfish.anno %>% 
#   filter(cluster_id %in% cl.data.meta$cluster_id) %>% 
#   filter(structure_id %in% roi.id)
select.merfish = merfish.anno %>% 
  filter(structure_id %in% roi.id)
num_ROI <- merfish.anno %>%
  filter(structure_id %in% roi.id) %>% 
  group_by(structure_acronym) %>% 
  summarise(n=n()) %>%
  pull(n,structure_acronym)
num_ROI <- as.matrix(num_ROI)    
sdx = match(roi.label,rownames(num_ROI))
num_ROI <- num_ROI[sdx,1]
# View(num_ROI)

num_cl.ccf <- matrix(0,nrow = length(cl.data.meta$cluster_id),ncol = length(roi.id))
rownames(num_cl.ccf) <- cl.data.meta$cluster_id
colnames(num_cl.ccf) <- roi.label
for (i in 1:length(cl.data.meta$cluster_id)) {
  for (j in 1:length(roi.id)) {
    sec <- select.merfish %>%
      filter(cluster_id %in% cl.data.meta$cluster_id[i]) %>%
      filter(structure_id %in% roi.id[j]) %>%
      pull(cell_id)
    num_cl.ccf[i,j] <- length(sec)
  }
}
# View(num_cl.ccf)

num_cl.act <- matrix(0, nrow = ncol(cl.AC.act), ncol = length(roi.id))
rownames(num_cl.act) = Beh_names
colnames(num_cl.act) = roi.label
prop_cl.act = num_cl.act
num_cl.inh = num_cl.act
prop_cl.inh = prop_cl.act
for (i in 1:ncol(cl.AC.act)) {
  num_cl.act[i,] <- colSums(num_cl.ccf[cl.AC.act[,i]>0,])
  prop_cl.act[i,] <- num_cl.act[i,]/num_ROI*100
  ind <- which(cl.AC.inh[,i]>0)
  if (length(ind) > 1) {
    num_cl.inh[i,] <- colSums(num_cl.ccf[ind,])
  } else {
    num_cl.inh[i,] <- num_cl.ccf[ind,]
  }
  prop_cl.inh[i,] <- num_cl.inh[i,]/num_ROI*100
}
# View(prop_cl.act)
# View(prop_cl.inh)

col_fun = colorRamp2(c(0,30), c("white", "red"))
# col_fun(seq(0, 30))
# Heatmap(prop_cl.act, name = "mat", col = col_fun)
pdf(file.path(outpath,"Heatmap_prop_cl.act.pdf"),height=2,width=8)
Heatmap(prop_cl.act, name = "mat", col = col_fun, row_names_side = "left",
        cluster_rows = FALSE, cluster_columns = FALSE)
dev.off()
pdf(file.path(outpath,"Heatmap_prop_cl.act_dend.pdf"),height=2.75,width=8)
Heatmap(prop_cl.act, name = "mat", col = col_fun, row_names_side = "left",
        cluster_rows = FALSE, column_dend_height = unit(2, "cm"))
dev.off()
col_fun = colorRamp2(c(0,20), c("white", "blue"))
pdf(file.path(outpath,"Heatmap_prop_cl.inh.pdf"),height=2,width=8)
Heatmap(prop_cl.inh, name = "mat", col = col_fun, row_names_side = "left",
        cluster_rows = FALSE, cluster_columns = FALSE)
dev.off()
pdf(file.path(outpath,"Heatmap_prop_cl.inh_adj.pdf"),height=2,width=3)
# tmp = prop_cl.inh[,c("PVH","AHN","SBPV","SCH","PVi","BST")]
tmp = prop_cl.inh[,c("AHN","SBPV","SCH","PVi","PMv","TMv","TMd")]
Heatmap(tmp, name = "mat", col = col_fun, row_names_side = "left",
        cluster_rows = FALSE, cluster_columns = FALSE )
dev.off()
