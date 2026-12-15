# map_Ref_onto_Query_RF_MERFISH.R  (original file name: map_Ref_onto_Query_RF_py_i_HYEA_v3_short.R)
#
# RF label transfer from the HY-EA reference onto the behavior MERFISH cells in the scVI latent
# space of run_scVI_AIT21_MERFISH.py (Methods, "scVI integration, label transfer, and 2nd data
# QC (behavior MERFISH)"; ED Figs 15-16, Suppl. Fig. 6).
# Run order: prepare_data_MERFISH_scVI.R -> run_scVI_AIT21_MERFISH.py -> this script ->
#            run_cal_knn_avg_zscore_MERFISH.R.
# Input : X_scVI.csv and adata.h5ad of the scVI run (folder AIT21_Mfish_491); anno.df.v9.parquet.
# RF    : run_RF.py (scikit-learn RandomForestClassifier, max_depth 20, random_state 1) with
#         200 trees, trained on up to 3,000 reference cells per SUPERTYPE (sample_cells, seed 1).
#         NOTE (Methods): l.372 says "as described above", i.e. 100 trees and 500 cells per
#         cluster at cluster level; this script uses 200 trees, 3,000 cells per supertype.
# Output: mapping_RF/AIT21_MERFISH_supertype_id_label.rfprob_nsub_3000.rda (data.frame y:
#         sample_id, pred, prob).
#         This flat nsub_3000 run is the final RF (confirmed 2026-12-15); run_cal_knn_avg_zscore_
#         MERFISH.R reads it (ind.set = 1). The figure scripts (HY_EA_Rev_Fig_S18_19_MERFISH.R,
#         S19.R l.137, S20.R l.115) load ...rfprob.rda (no pfix): for the paper this file was
#         renamed to that name by hand.
#
# Changes from the version used for the paper: paths and the conda environment replaced by
# placeholders; run_RF.py sourced from this repository. Code otherwise unchanged.

# Run in a container with R arrow and scrattch.hicat (the original used an internal Singularity image).

library(reticulate)
library(anndata)
# use_condaenv("cirro")
use_condaenv('cirro38')   # envs/cirro38.yml
library(dplyr)
library(arrow)
library(scrattch.hicat)
library(data.table)

fpath_WB <- "path/to/ABC-WMB/Common/"            # contains anno.df.v9.parquet
fpath_out <- "path/to/HY-EA/output"               # project output folder
fpath_py <- "path/to/HY-EA/scVI_integration_and_label_transfer"   # folder with run_RF.py
scVI_dir = file.path(fpath_out, "Data/scVI")

anno.df.all = open_dataset(file.path(fpath_WB,"anno.df.v9.parquet" ))
anno.df.all = anno.df.all %>% collect()
rownames(anno.df.all)<- anno.df.all$sample_id

reticulate::source_python(file.path(fpath_py,'run_RF.py'))

refstr = "AIT21"
ind_scVI = 3
fname.scVI = c("AIT21_Mfish_385","AIT21_Mul_Mfish_385","AIT21_Mfish_491","AIT21_Mul_Mfish_491")

setwd(file.path(scVI_dir,fname.scVI[ind_scVI]))
OUT_dir = "mapping_RF"
if(!file.exists(OUT_dir)) dir.create(OUT_dir)

rd = as.data.frame(read.csv("X_scVI.csv", header=T))
rd.sample_id = rd[,1]
rd.dat = rd[,-1]
rownames(rd.dat) = rd.sample_id
rm(rd)

ann = read_h5ad("adata.h5ad")
anno.df = ann$obs
ref.sample_id = rownames(anno.df[anno.df$tech %in% c("sc10Xv2","sc10Xv3"),]) 
MERFISH.sample_id = rownames(anno.df[anno.df$tech == "MERFISH",]) 
if (ind_scVI %in% grep("Mul",fname.scVI)) {
  Multiome.sample_id = rownames(anno.df[anno.df$tech == "Multiome",])
}
rm(ann)

norm.ref = as.matrix(rd.dat[match(ref.sample_id, rownames(rd.dat)),])
rownames(norm.ref) = ref.sample_id

print("# ref.cl")

cl.res = "supertype"
nsub = 3000
num_RF = 200

print("# query data")
query.sample_id = MERFISH.sample_id
querystr = "MERFISH"

pfix = paste0("nsub_",nsub)
# pfix = paste0("nsub_",nsub,".num_RF_",num_RF)
selected_label = paste0(cl.res,"_id_label")
ref.cl = anno.df.all[match(ref.sample_id, anno.df.all$sample_id), selected_label]
names(ref.cl) = ref.sample_id

print("# norm_train & cl_train")
sub_sample = sample_cells(ref.cl, nsub, seed=1)
sdx = match(sub_sample,  rownames(norm.ref)) 
norm_train = norm.ref[sdx,]
cl_train   = ref.cl[sub_sample]

norm_test = as.matrix(rd.dat[match(query.sample_id, rownames(rd.dat)),])
rownames(norm_test) = query.sample_id

y_pred  = run_RF(norm_train, cl_train, norm_test, num_RF)
rownames(y_pred) = rownames(norm_test)
y_est = colnames(y_pred)[apply(y_pred,1,which.max)]
names(y_est) = rownames(y_pred)
y_prob = apply(y_pred,1,max)
y = data.frame(sample_id=names(y_est), pred=y_est, prob=y_prob)

save(y, file=file.path(OUT_dir, paste0(refstr, "_", querystr, "_", selected_label, ".rfprob_",pfix,".rda")))

