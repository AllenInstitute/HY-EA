library(reticulate)
use_condaenv('cirro38', required = TRUE)   # NOTE: conda env with scikit-learn and imbalanced-learn for run_RF.py (checked below); see README
# Sanity check: confirm R is using cirro38 and it has imblearn
py_config()                        # "python:" should point inside .../envs/cirro38/
stopifnot(py_module_available("imblearn"))

source(file.path(fpath_R,"R_Util_DW.R"))
fpath_CK <- 'path/to/HY-EA/scVI_integration_and_label_transfer'   # NOTE: folder with run_RF.py (in this repository; the cluster run read it from a colleague's script folder)
reticulate::source_python(file.path(fpath_CK,'run_RF.py'))

refstr = "AIT21"
dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "all"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
# dat.name = "all"; gname.scVI = "marker"; model.scVI = "xlarge"

fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
fname.scVI = paste0("HY_EA.AIT21_",fname_post)
setwd(paste0(fpath_out_new,"/Analysis/scVI/",fname.scVI))

rd = as.data.frame(read.csv("X_scVI.csv", header=T))
rd.sample_id = rd[,1]
rd.dat = rd[,-1]
rownames(rd.dat) = rd.sample_id
rm(rd)

cl.res.all = c("class","subclass","supertype","cluster")
nsub.all = c(100000,7000,3000,500)
num_RF.all = c(200,200,200,100)

source(file.path(fpath_R,"read_h5ad_parts.R"))
h5 <- hdf5r::H5File$new("adata.h5ad", "r")
anno.df <- read_h5ad_df(h5, "obs")      # same data.frame as ann$obs
h5$close_all()

ref.dataset <- c("10xv2_ref","10xv3_ref")
ref.sample_id = rownames(anno.df[anno.df$Dataset %in% ref.dataset,])
query.dataset <- setdiff(unique(anno.df$Dataset),ref.dataset)
query.sample_id.all = list()
for (i in 1:length(query.dataset)) {
  tmp.sample_id = rownames(anno.df[anno.df$Dataset %in% query.dataset[i],])
  query.sample_id.all[[query.dataset[i]]] = tmp.sample_id
}

#############################################################################################
#RF label transfer
OUT_dir = "mapping_RF"; if(!file.exists(OUT_dir)) dir.create(OUT_dir)
norm.ref = as.matrix(rd.dat[match(ref.sample_id, rownames(rd.dat)),])
rownames(norm.ref) = ref.sample_id
ind.RF_cl_res = 4; 

for (ind_query in 1:length(query.dataset)) {
# for (ind_query in 25:28) {
  cl.res = cl.res.all[ind.RF_cl_res]
  nsub = nsub.all[ind.RF_cl_res]
  num_RF = num_RF.all[ind.RF_cl_res]
  
  query.sample_id = query.sample_id.all[[ind_query]]
  querystr = query.dataset[ind_query]
  print(paste0("query data: ",querystr))

  # pfix = paste0("nsub_",nsub)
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

  # save(y, file=file.path(OUT_dir, paste0(refstr, "_", querystr, "_", cl.res, ".rfprob_",pfix,".rda")))
  save(y, file=file.path(OUT_dir, paste0(refstr, "_", querystr, "_", cl.res, ".rda")))
}  

###########################################################################################
# Calculate knn_avg_zscore_dist2cl_centroid
source(file.path(fpath_R,"cal_knn_avg_zscore_dist2cl_centroid_util_new.R"))  # needs dplyr, foreach, doMC, BiocNeighbors
# source(file.path(fpath_R,"cal_knn_avg_zscore_dist2cl_centroid_util.R"))   # NOTE: older helper, not used for the final results (the line above is)
# source("path/to/Utility/cal_knn_avg_zscore_dist2cl_centroid_util.R")   # NOTE: not used for the final results

ind.res = 4; 
cl.df.all = list("",sc.df.v9,st.df.v9,cl.df)
cl.res = cl.res.all[ind.res]
cl.df.res = cl.df.all[[ind.res]]

selected_label = paste0(cl.res,"_id_label"); zlabel = "supertype_id_label"
ref.cl = anno.df.all[match(ref.sample_id, anno.df.all$sample_id), selected_label]
names(ref.cl) = ref.sample_id

OUT_dir = "knn_avg_zscore"; if(!file.exists(OUT_dir)) dir.create(OUT_dir)
for (ind_query in 1:length(query.dataset)) {
# for (ind_query in 22:23) {
  # ind_query = 16
  querystr = query.dataset[ind_query]
  print(paste0("query data: ",querystr))

  load(paste0("mapping_RF/", refstr, "_", querystr, "_", cl.res, ".rda"))
  rf.cl = y$pred
  rf.prob = y$prob
  query.cl = c(ref.cl,rf.cl)
  query.sample_id = c(ref.sample_id,y$sample_id)
  names(query.cl) = query.sample_id
  
  query.scVI = as.matrix(rd.dat[match(query.sample_id, rd.sample_id),])
  rownames(query.scVI) = query.sample_id
  
  fname = paste0("knn_avg_zscore/",refstr,".",querystr,".knn.hnsw.rda")   # new name: old RANN .knn.result.rda is not reused
  if (file.exists(fname)) {
    load(fname)
  } else {
    print("# calculating KNN using HNSW (approximate search)")
    knn.result <- build_hnsw_knn(query.scVI, k=15)   # list(index, distance), n x 15, self excluded
    save(knn.result, file=fname)
  }
  
  # fname = paste0("knn_avg_zscore/",refstr,".",querystr,".knn_avg_zscore.",cl.res,"_ref.centroid.rda")
  fname = paste0("knn_avg_zscore/",refstr,".",querystr,".knn_avg_zscore.",cl.res,"_z_",zlabel,"_ref.centroid.rda")
  ref.rd = as.matrix(rd.dat[match(ref.sample_id, rd.sample_id),])
  ref.cl.new = ref.cl
  
  ref.cl.centroid = unlist(apply(ref.rd, 2, function(x, y) {
    tmp=aggregate(x, list(y), mean) ;
    out=tmp$x ;
    names(out)=tmp$Group.1 ;
    return(out)
  }, ref.cl.new))
  
  print(paste0("zscore with ",zlabel,"mean/std"))
  knn_avg_zscore_cor <- cal_knn_avg_zscore_dist(
    rd.dat       = query.scVI,          # cells x scVI dims, rownames = sample_id
    cl           = query.cl,            # mapped labels, named by sample_id
    label_cl.df  = selected_label,      # cl.df column that query.cl values come from
    cl.df        = cl.df.res,
    knn.index    = knn.result$index,    # must be built on query.scVI, same row order
    knn.distance = knn.result$distance,
    # dist_method  = "cor",
    dist_method  = "euc",
    zlabel       = zlabel,
    cl.centroid  = ref.cl.centroid,     # rows = labels in query.cl, same columns as query.scVI
    K            = 15,
    zthr         = 5                  
    # zthr         = 3.5                  # clip z-scores at +/- 3.5, as in distance_qc.py
  )
  save(knn_avg_zscore_cor, file=fname)
}  

###########################################################################################
# Result check & generate a h5ad file for cirro
# source(file.path(fpath_R,"h5ad_to_seurat.R"))
# source(file.path(fpath_R,"R_Util_DW.R"))
# HY_EA.mdata <- h5ad_to_seurat(paste0(fpath_out_new,"/Data/scVI_input/Multiome_behavior_HY_EA_",dat.name,".h5ad"))
# HY_EA.rdata <- h5ad_to_seurat(paste0(fpath_out_new,"/Data/scVI_input/AIT21_HY_EA.h5ad"))
# HY_EA.edata <- h5ad_to_seurat(paste0(fpath_out_new,"/Data/scVI_input/external_HY_EA.h5ad"))
# HY_EA.AIT21_all <- merge(x = HY_EA.mdata, y = c(HY_EA.rdata,HY_EA.edata))
# rm(HY_EA.mdata,HY_EA.rdata,HY_EA.edata); gc()
# save(HY_EA.AIT21_all, file = paste0(fpath_out_new,"/Data/scVI_input/HY_EA.AIT21_all_",dat.name,".rda"))

load(paste0(fpath_out_new,"/Data/scVI_input/HY_EA.AIT21_all_",dat.name,".rda"))   # NOTE: written by lines 161-168 above (commented out); see README
emb <- as.matrix(rd.dat)
rownames(emb) <- rd.sample_id
# stopifnot(!anyDuplicated(rownames(emb)),all(colnames(HY_EA.AIT21_all) %in% rownames(emb)))
colnames(emb) <- paste0("scVI_", seq_len(ncol(emb)))

HY_EA.AIT21_all[["scvi"]] <- CreateDimReducObject(embeddings = emb, key = "scVI_",
                                                  assay = DefaultAssay(HY_EA.AIT21_all))

cl.res = "cluster"; zlabel = "supertype_id_label"
# Read every dataset's two .rda files in parallel, keeping only the columns needed
read_mapping <- function(querystr) {
  e <- new.env()
  load(paste0("mapping_RF/", refstr, "_", querystr, "_", cl.res, ".rda"), envir = e)
  load(paste0("knn_avg_zscore/", refstr, ".", querystr, ".knn_avg_zscore.", cl.res, "_z_", zlabel, "_ref.centroid.rda"), envir = e)
  list(y   = data.frame(pred = as.character(e$y$pred), prob = as.numeric(e$y$prob), row.names = rownames(e$y)),
       knn = e$knn_avg_zscore_cor[, c("avg.dist2ref", "zscore.avg.dist2ref")])
}
maps <- parallel::mclapply(query.dataset, read_mapping, mc.cores = 16)   # mc.cores = 1 on Windows
names(maps) <- query.dataset

# positions of ids in `where`; stop instead of guessing when an id is missing
pos <- function(ids, where, what) {
  p <- match(ids, where)
  if (anyNA(p)) stop(sum(is.na(p)), " cells not found in ", what, call. = FALSE)
  p
}

cells <- Cells(HY_EA.AIT21_all); n <- length(cells)
lab <- rep("", n)
prob <- avg.dist2ref <- zscore.avg.dist <- rep(NA_real_, n)

ref.pos <- pos(ref.sample_id, cells, "the Seurat object")
lab[ref.pos] <- as.character(anno.df.all[match(ref.sample_id, anno.df.all$sample_id), paste0(cl.res, "_id_label")])

for (i in seq_along(query.dataset)) {
  querystr <- query.dataset[i]; y <- maps[[i]]$y; knn <- maps[[i]]$knn
  ids <- query.sample_id.all[[i]]
  p   <- pos(ids, cells, "the Seurat object")
  iy  <- pos(ids, rownames(y),   paste0("y (", querystr, ")"))
  ik  <- pos(ids, rownames(knn), paste0("knn_avg_zscore_cor (", querystr, ")"))
  lab[p]             <- y$pred[iy]
  prob[p]            <- y$prob[iy]
  avg.dist2ref[p]    <- knn$avg.dist2ref[ik]
  zscore.avg.dist[p] <- knn$zscore.avg.dist2ref[ik]
  
  if (querystr == "Beh_Multiome") {          # this run also scored some reference cells; the rest stay NA
    ir <- match(ref.sample_id, rownames(y)); kr <- match(ref.sample_id, rownames(knn))
    message(querystr, ": scores for ", sum(!is.na(ir)), " of ", length(ref.sample_id), " reference cells")
    prob[ref.pos]            <- y$prob[ir]
    avg.dist2ref[ref.pos]    <- knn$avg.dist2ref[kr]
    zscore.avg.dist[ref.pos] <- knn$zscore.avg.dist2ref[kr]
  }
}
rm(maps)

HY_EA.AIT21_all <- AddMetaData(HY_EA.AIT21_all, data.frame(
  rf_AIT21_cluster_prob = prob, avg.dist2ref = avg.dist2ref, zscore.avg.dist = zscore.avg.dist,
  cluster_id_label = lab, row.names = cells))

summary(HY_EA.AIT21_all$rf_AIT21_cluster_prob)
summary(HY_EA.AIT21_all$avg.dist2ref)
summary(HY_EA.AIT21_all$zscore.avg.dist)

meta <- HY_EA.AIT21_all@meta.data 
LOI <- c("cluster_id","cluster_id_label","supertype_id","supertype_id_label",
         "subclass_id","subclass_id_label","class_id","class_id_label")
meta <- meta %>% left_join(cl.df[,LOI])

setnames(meta,
         c("cluster_id","cluster_id_label","supertype_id","supertype_id_label",
           "subclass_id","subclass_id_label","class_id","class_id_label"),
         c("rf_AIT21_cluster_id","rf_AIT21_cluster_id_label","rf_AIT21_supertype_id","rf_AIT21_supertype_id_label",
           "rf_AIT21_subclass_id","rf_AIT21_subclass_id_label","rf_AIT21_class_id","rf_AIT21_class_id_label"))

LOI <- c("rf_AIT21_cluster_id","rf_AIT21_cluster_id_label","rf_AIT21_supertype_id","rf_AIT21_supertype_id_label",
         "rf_AIT21_subclass_id","rf_AIT21_subclass_id_label","rf_AIT21_class_id","rf_AIT21_class_id_label")
rownames(meta) <- Cells(HY_EA.AIT21_all); HY_EA.AIT21_all@meta.data <- meta

z <- HY_EA.AIT21_all$zscore.avg.dist; thr_zscore = 2
HY_EA.AIT21_all$knn_zscore_flag <- factor(
  ifelse(is.na(z), "not computed", ifelse(z > thr_zscore, "> thr", "<= thr")),
  levels = c("> thr", "<= thr", "not computed"))
table(HY_EA.AIT21_all$knn_zscore_flag)

ind_cell = which(HY_EA.AIT21_all$knn_zscore_flag == "> thr")
table(HY_EA.AIT21_all$Dataset[ind_cell])/table(HY_EA.AIT21_all$Dataset)*100

# load("HY_EA.AIT21_all.rda")
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_F.HY_EA_",dat.name,".rda"))   # NOTE: Step_2 (line 266) saves Neuron_F.HY_EA.rda, without the suffix; see README
# ind_cell = which(HY_EA.AIT21_all$knn_zscore_flag == "<= thr")
# query.sample_id <- Reduce(intersect, list(query.sample_id.all[[1]],
#                                           colnames(HY_EA.AIT21_all)[ind_cell],
#                                           colnames(Neuron_F.HY_EA)))
# length(query.sample_id)
# Neuron_scVI.HY_EA = subset(Neuron_F.HY_EA, cells = query.sample_id)

Neuron_scVI.HY_EA <- Neuron_F.HY_EA; length(which(Cells(Neuron_F.HY_EA) != query.sample_id.all[[1]]))
LOI <- c("rf_AIT21_cluster_id","rf_AIT21_cluster_id_label","rf_AIT21_supertype_id","rf_AIT21_supertype_id_label",
         "rf_AIT21_subclass_id","rf_AIT21_subclass_id_label","rf_AIT21_class_id","rf_AIT21_class_id_label",
         "rf_AIT21_cluster_prob","avg.dist2ref","zscore.avg.dist","knn_zscore_flag")
Neuron_scVI.HY_EA <- AddMetaData(Neuron_scVI.HY_EA,
                                 metadata = HY_EA.AIT21_all@meta.data[colnames(Neuron_scVI.HY_EA), LOI])
save(Neuron_scVI.HY_EA, file=paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_scVI.HY_EA_",fname_post,".rda"))
write.csv(Neuron_scVI.HY_EA@meta.data, file = paste0(fpath_out_new,"/Data/csv/meta_Neuron_scVI.HY_EA_",fname_post,".csv"))
rm(Neuron_F.HY_EA); gc()
save(HY_EA.AIT21_all,file="HY_EA.AIT21_all.rda")

###########################################################################################
# Find filtered supertype (HY_EA; at first if needed)
OUT_dir = paste0(fpath_out_new, "/Data/csv/cell_type_info/",fname_post)
if(!file.exists(OUT_dir)) dir.create(OUT_dir)
cl.type <- c('HANN','knn','rf'); m <- 3
tmp_res_sc <- paste0(cl.type[m], "_AIT21_subclass_id_label")
tmp_res_st <- paste0(cl.type[m], "_AIT21_supertype_id_label")

# thr_nCell_sc <- 15; thr_nCell_st <- 5
thr_nCell_sc <- 10; thr_nCell_st <- 3
# BOI <- Behav.levels[1:10]
BOI <- Behav.levels

md <- Neuron_scVI.HY_EA@meta.data

# Cell counts: rows = every subclass in sc.df.HY_EA, columns = BOI conditions
nCell <- table(factor(md[[tmp_res_sc]], levels = unique(sc.df.HY_EA$subclass_id_label)),
               factor(md$Exp_condition_F, levels = BOI))

# Keep subclasses with >= thr_nCell_sc cells in every BOI condition
good.sc <- rownames(nCell)[rowSums(nCell < thr_nCell_sc) == 0]

sc.df.act <- sc.df.HY_EA %>% filter(subclass_id_label %in% good.sc)
write.csv(sc.df.act, file = paste0(OUT_dir,"/","sc.df.act_", cl.type[m], ".csv"))

st.id_label <- character(0)
for (sc in sc.df.act$subclass_id_label) {
  md.sc <- md[md[[tmp_res_sc]] %in% sc, , drop = FALSE]
  nCell <- table(as.character(md.sc[[tmp_res_st]]),
                 factor(md.sc$Exp_condition_F, levels = BOI))
  st.id_label <- c(st.id_label, rownames(nCell)[rowSums(nCell < thr_nCell_st) == 0])
}

st.df.act <- st.df.HY_EA %>% filter(supertype_id_label %in% st.id_label)
write.csv(st.df.act, file = paste0(OUT_dir,"/","st.df.act_", cl.type[m], ".csv"))

####################################################################################
# sample metadata correction (Maternal_Aggression) - Neuron
dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_scVI.HY_EA_",fname_post,".rda"))
meta <- Neuron_scVI.HY_EA@meta.data

table(meta$roi_d[meta$Exp_condition_F == "Maternal_Aggression"])
tmp_load <- c("1950_A01","1950_B01","1950_C01","1950_D01",
              "3676_C06","3681_A01","3681_B01","3681_C01",
              "3683_D03","3683_E03","3683_F03","3685_A05")
tmp_roi = matrix(NA,nrow=2,ncol=length(tmp_load));
colnames(tmp_roi) = tmp_load;
for (i in 1:length(tmp_load)) {
  tmp_roi[1,i] = unique(meta$roi[meta$load_name == tmp_load[i]])
  tmp_roi[2,i] = unique(meta$roi_d[meta$load_name == tmp_load[i]])
}
# View(tmp_roi)

meta$roi[meta$load_name == tmp_load[2]] = roi.levels[2]
meta$roi_d[meta$load_name == tmp_load[2]] = roi_d.levels[2]
meta$roi[meta$load_name == tmp_load[3]] = roi.levels[3]
meta$roi_d[meta$load_name == tmp_load[3]] = roi_d.levels[3]
table(meta$roi_d[meta$Exp_condition_F == "Maternal_Aggression"])

Neuron_scVI.HY_EA@meta.data <- meta
save(Neuron_scVI.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_scVI.HY_EA_",fname_post,".rda"))
write.csv(Neuron_scVI.HY_EA@meta.data, file = paste0(fpath_out_new,"/Data/csv/meta_Neuron_scVI.HY_EA_",fname_post,".csv"))
