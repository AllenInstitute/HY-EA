# HY_EA_Rev_Fig_S9_10_v1.R
# Extended Data Figs 7-8: confusion matrices of published annotations vs. RF-transferred labels
#   after scVI integration. Inputs ref_cl_F.csv and query_cl_F.csv list the cell types per panel.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types".
# Run R/final_revision/Step_0_Initialization.R first, including its MERFISH lines after
# line 105: it sets fpath_out_new, fpath_out, fpath_WB, fpath_R and the taxonomy and
# MERFISH tables used here. Labels (rf_AIT21_*) come from HY_EA.AIT21_all.rda, saved by
# R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R.
# Scripts are section-based / run interactively and share a workspace; see README.

setwd(paste0(fpath_out_new,"/Fig_S9_10"))
dat.name = "F"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "all"; gname.scVI = "HVG"; model.scVI = "xlarge"
# dat.name = "F"; gname.scVI = "marker"; model.scVI = "xlarge"
fname_post <- paste0(dat.name,"_",model.scVI,"_",gname.scVI)
fname.scVI = paste0("HY_EA.AIT21_",fname_post)
load(paste0(fpath_out_new,"/Analysis/scVI/",fname.scVI,"/HY_EA.AIT21_all.rda"))
meta <- HY_EA.AIT21_all@meta.data

OUT_dir = file.path("confusion_matrix",fname_post)
if(!file.exists(OUT_dir)) dir.create(OUT_dir, recursive = TRUE, showWarnings = FALSE)

fpath_data <- file.path(fpath_out_new,"Data/external")
ref_cl_F_all <- read.csv("ref_cl_F.csv", header = T, fileEncoding = "UTF-8-BOM")
query_cl_F_all <- read.csv("query_cl_F.csv", header = T, fileEncoding = "UTF-8-BOM")
names.querystr <- names(query_cl_F_all)

####################################################################################
# confusion matrix (pre)
ind_query <- 8   # NOTE: panel 1-13 (one per entry of querystr); run the rest of the script once per panel
querystr <- c("Kim_VMH_2019","Liu_VMH_2021","Affinati10x_2021","Knoedler_VMH_2022",
              "CampbellDropseq","Rupp10x","Xu_PVN_2020","Knoedler_POA_2022","Moffit10x",
              "Knoedler_POA_2022","Moffit10x","Knoedler_BNST_2022","Welch_BNST_2019")
COI <- c('Author_CellType','Author_CellType','VMH_cluster','Author_CellType',
         'Author_CellType','Author_CellType','Author_CellType','Author_CellType',
         'Author_CellType','Author_CellType','Author_CellType','Author_CellType','Author_CellType')
fheight_r_st <- c(15,15,10,10,10,10,5,20,20,20,20,15,25)
fheight_r_cl <- c(40,25,20,20,20,20,10,40,40,40,40,35,45)
fheight_F <- c(7,7,7,7,7,7,5,7,7,5.5,5.5,8.5,8.5)
fwidth <- c(7.5,7.5,6.5,5.5,6,4.5,5,4.5,3.5,4,4,4.75,4.5)
ref_cl_name <- c("VMH","VMH","VMH","VMH","ARH","ARH","PVH","MPN_GABA","MPN_GABA",
                 "MPN_Glut","MPN_Glut","BSTp_GABA","BSTp_GABA")

batch <- paste0(querystr[ind_query],"_10x_HY_EA")
temp.data <- readRDS(paste0(fpath_data,"/",querystr[ind_query],".rds"))

#####################################################################################
# confusion matrix (post)
LOI <- c("sample_id","rf_AIT21_cluster_id","rf_AIT21_cluster_id_label","rf_AIT21_supertype_id","rf_AIT21_supertype_id_label",
         "rf_AIT21_subclass_id","rf_AIT21_subclass_id_label","rf_AIT21_class_id","rf_AIT21_class_id_label")
meta$sample_id <- rownames(meta)
temp.data$sample_id <- Cells(temp.data)
temp.meta <- temp.data@meta.data
table(temp.meta[,COI[ind_query]])

query.sample_id = rownames(meta[meta$Dataset %in% querystr[ind_query],])
ref.meta <- meta %>% filter(sample_id %in% query.sample_id)
temp.meta <- temp.meta %>% filter(sample_id %in% query.sample_id) %>%
  left_join(ref.meta[,LOI])
table(temp.meta[,COI[ind_query]])
all.cells <- temp.meta$sample_id

# # option-1
# ref.level='supertype'
# fheight = 30
# fheight_r = fheight_r_st[ind_query]
# ref.cl.df = cl.df.HY_EA
# option-2
ref.level='cluster'
fheight = 48
fheight_r = fheight_r_cl[ind_query]
ref.cl.df = cl.df.HY_EA

id_str = paste0(ref.level, "_id")
label_str = paste0(ref.level, "_label")
id_label_str = paste0(ref.level, "_id_label")

ref.cl.df = as.data.frame(ref.cl.df)
cl.df_s = data.frame(cl=ref.cl.df[, id_str],
                   cluster_label = ref.cl.df[, id_label_str])
cl.df_s = unique(cl.df_s)
rownames(cl.df_s) = cl.df_s$cl
refstr <- "rf_AIT21"

ref.cl = temp.meta[,paste0(refstr,"_",id_str)]
names(ref.cl) = all.cells
query.cl = as.factor(temp.meta[,COI[ind_query]])
names(query.cl) = names(ref.cl)
ind_cell = which(query.cl != "")
ref.cl = ref.cl[ind_cell]
query.cl = query.cl[ind_cell]
# table(query.cl)

cm <- compare_annotate(query.cl, ref.cl, cl.df_s, 
                       rename=F, reorder=F, do.droplevels = FALSE)
# cm$g
ggsave(cm$g + ggtitle(paste0(names.querystr[ind_query],"_",COI[ind_query],' vs HY-EA_scVI_RF_',ref.level)),
       file=paste0(OUT_dir,"/",refstr,"_",names.querystr[ind_query],"_",COI[ind_query],"_",ref.level,".pdf"),height=fheight, width=fwidth[ind_query])
# dev.off()

cm <- compare_annotate(query.cl, ref.cl, cl.df_s, rename=F)
ggsave(cm$g + ggtitle(paste0(names.querystr[ind_query],"_",COI[ind_query],' vs HY-EA_scVI_RF_',ref.level)),
       file=paste0(OUT_dir,"/",refstr,"_",names.querystr[ind_query],"_",COI[ind_query],"_",ref.level,"_reduced.pdf"),height=fheight_r, width=fwidth[ind_query])

ref_cl_F <- ref_cl_F_all[,ref_cl_name[ind_query]]; ref_cl_F = ref_cl_F[!is.na(ref_cl_F)]
# query_cl_F <- query_cl_F_all[,querystr[ind_query]]; query_cl_F = query_cl_F[query_cl_F!=""]
query_cl_F <- query_cl_F_all[,names.querystr[ind_query]]; query_cl_F = query_cl_F[query_cl_F!=""]

unique(temp.meta[,COI[ind_query]])
temp.meta_F <- temp.meta %>% filter(.data[[COI[ind_query]]] %in% query_cl_F)

ref.cl = temp.meta_F[,paste0(refstr,"_",id_str)]
names(ref.cl) =temp.meta_F$sample_id
query.cl = factor(temp.meta_F[,COI[ind_query]],levels=query_cl_F)
names(query.cl) = names(ref.cl)
ind_cell = which(query.cl != "")
ref.cl = ref.cl[ind_cell]
query.cl = query.cl[ind_cell]
# table(query.cl)

cl.df.new <- cl.df_s[match(ref_cl_F, cl.df_s$cl, nomatch = 0),]
cm <- compare_annotate(query.cl, ref.cl, cl.df.new, rename=F, reorder=F, do.droplevels = FALSE)
ggsave(cm$g + ggtitle(paste0(names.querystr[ind_query],"_",COI[ind_query],' vs HY-EA_scVI_RF_',ref.level)),
       file=paste0(OUT_dir,"/",refstr,"_",names.querystr[ind_query],"_",COI[ind_query],"_",ref.level,"_F.pdf"),height=fheight_F[ind_query], width=fwidth[ind_query])
