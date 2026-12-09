# HY_EA_Rev_Fig_S17.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# It filtered the July (Libra) DE tables. The final DEGs come from
# R/final_revision/3_DEG/Step_5_DEG_v2.R and are filtered in
# Matlab/final_revision/HY_EA_Rev_Fig_S17_v3.m.
# Behavior DEG tables filtered at fold change 1.5 (inputs for Extended Data Figs 11b and 14).
# It reads the per-contrast DE tables of the July version (Libra); see superseded/README.md.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

genes.all <- Features(Neuron_F.HY_EA)
genes.mt <- genes.all[grep("^mt-", genes.all, value = FALSE)]

write.csv(genes.all, file = "genes.all.csv")
write.csv(genes.IEGs, file = "genes.IEGs.csv")
write.csv(genes.qc, file = "genes.qc.csv")
write.csv(genes.sex, file = "genes.sex.csv")
write.csv(genes.mt, file = "genes.mt.csv")

########################################################################################
# DE Analysis
BOI <- Behav.levels
ind_BOI <- matrix(0,nrow=8,ncol=2)
ind_BOI[,1] <- c(1,1,2,4,6,8,8,9)
ind_BOI[,2] <- c(2,3,3,5,7,9,10,10)

de_type <- c("LRT","QLF")
cl.levels <- c("sc","st","cl")
thr_pval = 0.05
thr_FC = 1.5

for (k in 1:nrow(ind_BOI)) {
  for (m in 1:length(de_type)) {
    for (i in 3:length(cl.levels)) {
      info.DE <- read.csv(paste0("path/to/DE_edgeR_",cl.levels[i],"_",ind_BOI[k,1],"_",ind_BOI[k,2],"_",de_type[m],".csv"), header = TRUE)
      info.DE$X <- NULL

      DE_UP <- filter(info.DE, p_val_adj < thr_pval & avg_logFC > log2(thr_FC))
      DE_DOWN <- filter(info.DE, p_val_adj < thr_pval & avg_logFC < -log2(thr_FC))

      write.csv(DE_UP, file = paste0("path/to/DE_edgeR_",cl.levels[i],"_UP_",ind_BOI[k,1],"_",ind_BOI[k,2],"_",de_type[m],".csv"))
      write.csv(DE_DOWN, file = paste0("path/to/DE_edgeR_",cl.levels[i],"_DOWN_",ind_BOI[k,1],"_",ind_BOI[k,2],"_",de_type[m],".csv"))
    }
  }
}
