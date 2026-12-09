# Recompute zscore.avg.dist2ref in the saved knn_avg_zscore files with the fixed util,
# without rerunning the KNN / distance steps (z only depends on cl, avg.dist2ref and cl.df).
# Needs from your Step_4 script: fpath_R, refstr, cl.res, selected_label, zlabel, cl.df.res, query.dataset
source(file.path(fpath_R, "cal_knn_avg_zscore_dist2cl_centroid_util_new.R"))   # the fixed version

cl.label.df <- unique(as.data.frame(cl.df.res)[, c(selected_label, zlabel)])
colnames(cl.label.df) <- c("cl", zlabel)
for (querystr in query.dataset) {
  fname <- paste0("knn_avg_zscore/", refstr, ".", querystr, ".knn_avg_zscore.", cl.res, "_z_", zlabel, "_ref.centroid.rda")
  file.copy(fname, sub("\\.rda$", ".before_zfix.rda", fname))  # keep the old file (not overwritten if it exists)
  load(fname)                                                  # -> knn_avg_zscore_cor
  cl  <- setNames(as.character(knn_avg_zscore_cor$cl), knn_avg_zscore_cor$sample_id)
  avg <- setNames(knn_avg_zscore_cor$avg.dist2ref, knn_avg_zscore_cor$sample_id)
  z   <- zscore_within_label(cl, avg, cl.label.df, sd.thr = NA, my_label = zlabel, zthr = 3.5)[[zlabel]]
  knn_avg_zscore_cor$zscore.avg.dist2ref <- unname(z[knn_avg_zscore_cor$sample_id])
  message(querystr, ": z-scores for ", sum(!is.na(knn_avg_zscore_cor$zscore.avg.dist2ref)), " of ", nrow(knn_avg_zscore_cor), " cells")
  save(knn_avg_zscore_cor, file = fname)
}
