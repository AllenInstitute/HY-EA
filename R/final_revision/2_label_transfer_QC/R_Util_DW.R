# R_Util_DW.R
# fill_labels(): copies labels from a source table into an object's cells by cell ID.
# Sourced by Step_4_RF_label_transfer_v3.R (line 7); not called in the paper run.

fill_labels <- function(lab, cells, src_ids, src_labels) {
  idx <- match(cells, src_ids)               # row in the source for each object cell
  has <- !is.na(idx)
  lab[has] <- as.character(src_labels[idx[has]])
  message(sum(has), " of ", length(src_ids), " source cells found in the object")
  lab
}
