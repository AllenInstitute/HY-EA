# run_cal_knn_avg_zscore_MERFISH.R  (original file name: run_cal_knn_avg_zscore_dist2cl_centroid.faster_DW_v5_short.R)
#
# Mapping-quality QC of the RF-transferred MERFISH labels: distance of each cell (reference and
# MERFISH) to the reference centroid of its supertype in the scVI latent space, z-scored within
# supertype, with a kNN average (RANN::nn2, k = 15, exact Euclidean search).
# Run after map_Ref_onto_Query_RF_MERFISH.R.
# Output: knn_avg_zscore/AIT21_Mfish.MERFISH.knn_avg_zscore.supertype<pfix>_ref.centroid.rda
#         (knn_avg_zscore_cor: sample_id, raw.dist, raw.zscore, avg.zscore, ...). The figure
#         scripts filter cells with rf_prob > 0.35 and raw.zscore < 1.25.
#
# NOTE: cal_knn_avg_zscore_dist() comes from cal_knn_avg_zscore_dist2cl_centroid_util.R (deposited
#   next to this script; the original util, confirmed by the author 2026-12-15 as the one used). It is
#   not the rewritten _util_new.R used by Step_4. The call as received passed the reference centroids,
#   K and knn.flag, which this util does not accept; the call is changed to the util's arguments (the
#   received call is kept as a comment). The output has sample_id, raw.zscore and avg.zscore; the
#   figure scripts also read raw.dist, which is absent and so stays NULL there (no effect).
# NOTE (Methods): this util measures (1 - Pearson r)/2 to the MEDIAN of all cells of the same supertype
#   (reference and MERFISH together; ref.cl.centroid below is computed but not used), and z-scores it
#   within supertype. The figures filter on this raw.zscore, which is not kNN-smoothed. The Methods
#   (l.374) describe Euclidean distance to the reference centroid with kNN smoothing. The util's
#   avg.zscore is not usable (see the util header).
# NOTE: the final RF is the flat nsub_3000 run (confirmed 2026-12-15), so ind.set is set to 1
#   (pfix "_nsub_3000"; the file as received had ind.set = 2, "_lv3_nsub_3000"). The output is
#   then ...knn_avg_zscore.supertype_nsub_3000_ref.centroid.rda; the figure scripts read
#   ...knn_avg_zscore.supertype_ref.centroid.rda (no pfix): for the paper the output was renamed
#   to that name by hand.
#
# Changes from the version used for the paper: paths, the conda environment and the taxonomy
# Google Sheet URL replaced by placeholders (ssw as in Step_0_Initialization.R l.29); ind.set
# 2 -> 1 (see NOTE above); the util call changed to the util's arguments (see NOTE); the optional "subsampling if necessary" block (COI.id = c(128,129),
# restricting to two subclasses) removed, as it was skipped for the paper run (all cells used).
# Code otherwise unchanged.

# Run in a container with R arrow and scrattch.hicat (the original used an internal Singularity image).

library(reticulate)
use_condaenv('cirro38')   # envs/cirro38.yml
library(anndata)
library(data.table)
library(dplyr)
library(BiocNeighbors)
library(arrow)

WMB_dir = "path/to/ABC-WMB/QCed"   # only used for filtering_dir, which is not used below
fpath_WB <- "path/to/ABC-WMB/Common/"            # contains anno.df.v9.parquet
fpath_out <- "path/to/HY-EA/output"               # project output folder
fname.scVI = c("AIT21_Mfish_385","AIT21_Mul_Mfish_385","AIT21_Mfish_491","AIT21_Mul_Mfish_491")

filtering_dir = file.path(WMB_dir, 'WMB3/Filtering')
scVI_dir = file.path(fpath_out, "Data/scVI")

source("cal_knn_avg_zscore_dist2cl_centroid_util.R")   # deposited next to this script (path/to/ if run elsewhere)
# source(file.path(scVI_dir, 'knn_avg_zscore/cal_knn_avg_zscore_dist2cl_centroid_util.R'))

library(googlesheets4)
tmp=googlesheets4::gs4_deauth()
ssw <- "path/to/AIT21_taxonomy_sheet"   # Google Sheet with sheets cl.df.v9_230722, subclass.v9, supertype.v9 (as in Step_0 l.29)
cl.df <- read_sheet(ssw, sheet="cl.df.v9_230722")
cl.df$cl <- as.character(as.integer(cl.df$cl))
cl.df$size = cl.df$v2.size + cl.df$v3.size
cl.df.clean <- cl.df[cl.df$class_label != "LQ",]
sc.df.v9 <- read_sheet(ssw, sheet="subclass.v9")
st.df.v9 <- read_sheet(ssw, sheet="supertype.v9")

anno.df.all = open_dataset(file.path(fpath_WB,"anno.df.v9.parquet" ))
anno.df.all = anno.df.all %>% collect()
rownames(anno.df.all)<- anno.df.all$sample_id

ind_scVI = 3
str_scVI = unlist(strsplit(fname.scVI[ind_scVI],"_491"))

setwd(file.path(scVI_dir,fname.scVI[ind_scVI]))
ann = read_h5ad("adata.h5ad")
anno.df = ann$obs
sample_id = list()
sample_id[["ref"]] = rownames(anno.df[anno.df$tech %in% c("sc10Xv2","sc10Xv3"),]) 
sample_id[["MERFISH"]] = rownames(anno.df[anno.df$tech == "MERFISH",]) 
if (ind_scVI %in% grep("Mul",fname.scVI)) {
  sample_id[["Multiome"]] = rownames(anno.df[anno.df$tech == "Multiome",])
}
rm(ann)

#################################
# annotation/RF label
#################################
ind.res = 2; ind.set = 1;   # final RF: flat nsub_3000 (received file: ind.set = 2, "_lv3_nsub_3000")
cl.res.all = c("subclass","supertype","cluster")
pfix.all = list(c("_nsub_7000","_lv4_nsub_7000"),c("_nsub_3000","_lv3_nsub_3000","_lv4_nsub_3000"),
                c("_nsub_500.num_RF_100","_lv2_nsub_500","_lv3_nsub_500","_lv4_nsub_500"))
cl.df.all = list(sc.df.v9,st.df.v9,cl.df.clean)
cl.res = cl.res.all[ind.res]
pfix = pfix.all[[ind.res]][ind.set]
cl.df = cl.df.all[[ind.res]]

querystr = "MERFISH"
# querystr = "Multiome"

selected_label = paste0(cl.res,"_id_label")
ref.cl = anno.df.all[match(sample_id[["ref"]], anno.df.all$sample_id), selected_label]
names(ref.cl) = sample_id[["ref"]]

load(file=paste0("mapping_RF/AIT21_",querystr,"_",selected_label,".rfprob",pfix,".rda"))
rf.cl = y$pred
rf.prob = y$prob
query.cl = c(ref.cl,rf.cl)
query.sample_id = c(sample_id[["ref"]],y$sample_id)

names(query.cl) = query.sample_id

#################################
# latent space
#################################
# if (!exists("query.scVI")) {
  rd = as.data.frame(read.csv("X_scVI.csv", header=T))
  rd.sample_id = rd[,1]
  rd.dat = rd[,-1]
  query.scVI = as.matrix(rd.dat[match(query.sample_id, rd.sample_id),])
  rownames(query.scVI) = query.sample_id
  rm(rd)
# }

#################################
# knn pre-calculated?
#################################
fname = paste0("knn_avg_zscore/",str_scVI,".",querystr,".knn.result.rda")
# fname = paste0("knn_avg_zscore/",str_scVI,".",querystr,".knn.result_all.rda")
if (file.exists(fname)) {
   load(fname)
} else {
   library(BiocNeighbors)
   knn.result <- RANN::nn2(data=query.scVI, k=15)
   save(knn.result, file=fname)
}
my.knn.index = knn.result$nn.idx
rownames(my.knn.index) = query.sample_id

#################################
# now we are ready
#################################
fname = paste0("knn_avg_zscore/",str_scVI,".",querystr,".knn_avg_zscore.",cl.res,pfix,"_ref.centroid.rda")
ref.rd = as.matrix(rd.dat[match(sample_id[["ref"]], rd.sample_id),])
ref.cl.new = ref.cl
# fname = paste0("knn_avg_zscore/",str_scVI,".",querystr,".knn_avg_zscore.",cl.res,"_all.centroid.rda")
# ref.rd = as.matrix(rd.dat[match(query.sample_id, rd.sample_id),])
# ref.cl.new = query.cl

ref.cl.centroid = unlist(apply(ref.rd, 2, function(x, y) {
  tmp=aggregate(x, list(y), mean) ;
  out=tmp$x ;
  names(out)=tmp$Group.1 ;
  return(out)
}, ref.cl.new))

print(paste0("zscore with ",cl.res,"mean/std"))

#if you already calculate knn.index, pass it as input instead of NULL. 
# Call as received (does not match the util's arguments):
# knn_avg_zscore_cor = 
#   cal_knn_avg_zscore_dist(ref.cl.centroid, query.scVI, query.cl, selected_label, cl.df, knn.index=knn.result, 
#                           dist_method="cor", zlabel=selected_label, K=15, knn.flag=FALSE)
knn_avg_zscore_cor = 
  cal_knn_avg_zscore_dist(query.scVI, query.cl, selected_label, cl.df, knn.index=my.knn.index,
                          dist_method="cor", zlabel=selected_label)
save(knn_avg_zscore_cor, file=fname)


