# Behavior_snRNAseq_step_3_DE.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# This version ran the behavior DEGs through Libra::run_de. The final DEGs call edgeR
# directly: R/final_revision/3_DEG/Step_5_DEG_v2.R.
# Behavior + snRNA-seq pipeline, step 3: differential expression (edgeR).
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

# .libPaths(...)   # NOTE: set your R library path(s) here if needed

################################################################################################################
# Apply scVI results (at first if needed)
load("path/to/Neuron_F.HY_EA_AIT21.rda")
pred.df.behavior <- read.csv("path/to/scVI_pred_df_behavior.csv")

all.cells <- colnames(Neuron_F.HY_EA@assays$RNA@counts)
sdx = match(all.cells,pred.df.behavior$sample_id)

Neuron_F.HY_EA$HANN_AIT21_subclass_id_label <- pred.df.behavior$HANN_subclass_id_label[sdx]
Neuron_F.HY_EA$HANN_AIT21_supertype_id_label <- pred.df.behavior$HANN_supertype_id_label[sdx]
Neuron_F.HY_EA$HANN_AIT21_cluster_id_label <- pred.df.behavior$HANN_cluster_id_label[sdx]
Neuron_F.HY_EA$knn_AIT21_subclass_id_label <- pred.df.behavior$knn_AIT21_subclass_id_label[sdx]
Neuron_F.HY_EA$knn_AIT21_supertype_id_label <- pred.df.behavior$knn_AIT21_supertype_id_label[sdx]
Neuron_F.HY_EA$knn_AIT21_cluster_id_label <- pred.df.behavior$knn_AIT21_cluster_id_label[sdx]
Neuron_F.HY_EA$rf_AIT21_subclass_id_label <- pred.df.behavior$rf_AIT21_subclass_id_label[sdx]
Neuron_F.HY_EA$rf_AIT21_supertype_id_label <- pred.df.behavior$rf_AIT21_supertype_id_label[sdx]
Neuron_F.HY_EA$rf_AIT21_cluster_id_label <- pred.df.behavior$rf_AIT21_cluster_id_label[sdx]

################################################################################################################
# DE - edgeR
library(Libra)

BOI <- Behav.levels[1:10]
ind_BOI <- matrix(0,nrow=6,ncol=2)
ind_BOI[,1] <- c(1,1,4,6,8,9)
ind_BOI[,2] <- c(2,3,5,7,9,10)

de_type <- c("LRT")
ident.beh <- c("Exp_con")
thr_p_adj = 0.05
thr_FC = 1.5
thr_nCell_cl = 5

fpath_DE <- "/path/to/behavior_scVI_rf_new/"
if(!file.exists(fpath_DE)) dir.create(fpath_DE)

type.levels.DE <- c("rf_AIT21_subclass_id_label","rf_AIT21_supertype_id_label","rf_AIT21_cluster_id_label")
meta = Neuron_F.HY_EA@meta.data
bad_cl <- vector(mode='list', length=nrow(ind_BOI)) 
bad_cl[[1]] <- c("1455 SI-MPO-LPO Lhx8 Gaba_5","1505 PVR Six3 Sox3 Gaba_1")
bad_cl[[2]] <- c("2136 SI-MA-LPO-LHA Skor1 Glut_1")
bad_cl[[3]] <- c("1209 MEA-BST Sox6 Gaba_4","1363 CEA-AAA-BST Six3 Sp9 Gaba_4",
                 "2023 COAa-PAA-MEA Barhl2 Glut_1","2043 COAa-PAA-MEA Barhl2 Glut_7",
                 "2104 LHA Barhl2 Glut_1","2366 PVH-SO-PVa Otp Glut_1",
                 "2486 PH Pitx2 Glut_2","2537 PH-SUM Foxa1 Glut_1")

Idents(Neuron_F.HY_EA) <- ident.beh
for (k in 1:nrow(ind_BOI)) {
  tmp <- read.csv(paste0("/path/to/behavior_cl_",ind_BOI[k,1],"_",ind_BOI[k,2],".csv"), header = TRUE)
  cl.id_label <- tmp[,2]
  cl.id_label <- intersect(cl.id_label,cl.df.act$cluster_id_label)
  temp.data.k <- subset(Neuron_F.HY_EA, idents = BOI[ind_BOI[k,]])
  Idents(temp.data.k) <- type.levels.DE[1]
  temp.data.sc <- subset(temp.data.k, idents = sc.df.act$subclass_id_label)
  Idents(temp.data.k) <- type.levels.DE[2]
  temp.data.st <- subset(temp.data.k, idents = st.df.act$supertype_id_label)
  Idents(temp.data.k) <- type.levels.DE[3]
  COI <- setdiff(cl.id_label,bad_cl[[k]])
  temp.data.cl <- subset(temp.data.k, idents = COI)
  list.data = list(temp.data.sc,temp.data.st,temp.data.cl)
  min_reps = c(2,2,1)
  
  for (m in 1:length(de_type)) {
    for (i in 1:length(type.levels.DE)) {
      DE_cl = run_de(list.data[[i]], replicate_col = "external_donor_name",
                     cell_type_col = type.levels.DE[i],
                     label_col = ident.beh,
                     de_family = "pseudobulk", de_method = "edgeR", de_type = de_type[m], n_threads = 16,
                     min_reps = min_reps[i])
      DE_cl = as.data.frame(DE_cl)
      
      DE_cl_UP <- filter(DE_cl, p_val_adj < thr_p_adj & avg_logFC > log2(thr_FC))
      DE_cl_DOWN <- filter(DE_cl, p_val_adj < thr_p_adj & avg_logFC < -log2(thr_FC))
      
      write.csv(DE_cl, file = paste0(fpath_DE,"DE_edgeR_",cl.levels[i],"_",ind_BOI[k,1],"_",ind_BOI[k,2],"_",de_type[m],".csv"))
      write.csv(DE_cl_UP, file = paste0(fpath_DE,"DE_edgeR_",cl.levels[i],"_UP_",ind_BOI[k,1],"_",ind_BOI[k,2],"_",de_type[m],".csv"))
      write.csv(DE_cl_DOWN, file = paste0(fpath_DE,"DE_edgeR_",cl.levels[i],"_DOWN_",ind_BOI[k,1],"_",ind_BOI[k,2],"_",de_type[m],".csv"))
    }
  }
}














