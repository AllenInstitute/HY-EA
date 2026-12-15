# prepare_data_MERFISH_scVI.R  (original file name: prepare_data_DW.R)
#
# Builds the input h5ad files for the behavior MERFISH scVI integration
# (Methods, "scVI integration, label transfer, and 2nd data QC (behavior MERFISH)").
# Run this first, then run_scVI_AIT21_MERFISH.py on HY_EA.AIT21_Mfish.wo_ieg.h5ad.
#
# Genes  : genes.no_blanks.csv (500-gene MERFISH panel) minus IEGs.csv (9 IEGs) = 491 genes.
# MERFISH: behavior MERFISH cells with 100 < volume < 3000, 50 < total counts < 3000,
#          > 15 detected genes, final_qc_passed, mapped (MapMyCells) to classes 11-16
#          -> 553,993 cells; obs 'tech' = "MERFISH".
# Ref    : ABC-WMB (AIT21) 10x v2 + v3 cells of classes 11-16 (anno.df.v9) -> 295,448 cells;
#          obs 'tech' = obs 'batch' (sc10Xv2 / sc10Xv3).
# Output : HY_EA.AIT21_Mfish.wo_ieg.h5ad (ref + MERFISH; 849,441 cells x 491 genes), used by
#          run_scVI_AIT21_MERFISH.py; also HY_EA.AIT21_Mul_Mfish.wo_ieg.h5ad (ref + behavior
#          snRNA-seq + MERFISH).
#
# Changes from the version used for the paper (same results):
#  - paths replaced by placeholders; conda environment given by name (envs/cirro38.yml);
#  - the two write_h5ad() calls for the intermediate files are active (they were commented
#    out, but the files are read back below);
#  - the 10x v2 and v3 slices are processed in a loop (the original read both into `rdata`
#    and was run twice, switching the commented write_h5ad line);
#  - the repeated anno.df.v9 load is removed.
#
# NOTE (Methods): the MERFISH filter here uses > 15 detected genes; the Methods QC paragraph
#   says > 6 detected genes. 553,993 cells result from the > 15 threshold.
# NOTE: HYclass takes positions 11:16 of the sorted class-name table; this selects classes
#   11-16 only if every class 01-10 occurs in the MERFISH data. The cell count matches the
#   paper, so it did for this run; check this if the input changes.

library(arrow)
library(dplyr)
library(reticulate)
use_condaenv('cirro38')   # envs/cirro38.yml
library(anndata)

fpath_WB    <- "path/to/ABC-WMB/Common/"            # contains anno.df.v9.parquet
fpath_out   <- "path/to/HY-EA/output"               # project output folder
fpath_AIT21 <- "path/to/AIT21_rawcount_h5ad/"       # AIT21_10Xv2/v3.all.rawcount.h5ad
scVI_dir = file.path(fpath_out, "Data/scVI")

anno.df.all = open_dataset(file.path(fpath_WB,"anno.df.v9.parquet" ))
anno.df.all = anno.df.all %>% collect()
rownames(anno.df.all)<- anno.df.all$sample_id
ref.sample_id = anno.df.all$sample_id[anno.df.all$class_id %in% c(11:16)]

setwd(file.path(scVI_dir,"input_data"))
genes = read.csv("genes.no_blanks.csv")$x
ieg = read.csv("IEGs.csv", header=F)[,1]
marker = setdiff(genes, ieg)

# Multiome data
adata = read_h5ad("Multiome_behavior_HY_EA.h5ad")
mdata = adata[,marker]
write_h5ad(mdata, file="Multiome_behavior_HY_EA.wo_ieg.h5ad")

# MERFISH data
adata = read_h5ad("MERFISH_behavior_whole.h5ad")
sdata = adata[,marker]
sdata$obs['tech']="MERFISH"

sdata.obs = sdata$obs
sdata.obs$sample_id = sdata$obs_names
TT=table(sdata.obs$flat_mmc_class_name)
HYclass = names(TT)[11:16]

sdata.sel.sample_id = sdata.obs %>% filter((volume > 100) & (volume < 3000)) %>% filter((total_counts_no_blanks > 50) & (total_counts_no_blanks < 3000)) %>% filter(n_genes_by_counts_no_blanks > 15) %>% filter(flat_mmc_class_name %in% HYclass) %>% filter(final_qc_passed==TRUE) %>% pull(sample_id)
length(sdata.sel.sample_id)

sdata = sdata[match(sdata.sel.sample_id, sdata$obs_names),]
write_h5ad(sdata, file="MERFISH_behavior_HY_EA.wo_ieg.h5ad")

#scRNAseq data (pre)
for (v in c("v2", "v3")) {
  rdata = read_h5ad(file.path(fpath_AIT21, paste0("AIT21_10X", v, ".all.rawcount.h5ad")))
  rdata.obs = rdata$obs
  rdata.sel.sample_id = rdata.obs %>% filter(sample_id %in% ref.sample_id) %>% pull(sample_id)
  rdata = rdata[match(rdata.sel.sample_id, rdata$obs_names),]
  print(dim(rdata))
  write_h5ad(rdata, file=paste0("AIT21_HY_EA_", v, ".h5ad"))
}

#scRNAseq data (post)
rdata.10xv2 = read_h5ad("AIT21_HY_EA_v2.h5ad")
rdata.10xv3 = read_h5ad("AIT21_HY_EA_v3.h5ad")

rdata = anndata::concat(list(rdata.10xv2, rdata.10xv3), join='inner', merge='same')

rdata = rdata[, marker]
rdata$obs['tech'] = rdata$obs['batch']
write_h5ad(rdata, file="AIT21_HY_EA.wo_ieg.h5ad")

mdata = read_h5ad("Multiome_behavior_HY_EA.wo_ieg.h5ad")
sdata = read_h5ad("MERFISH_behavior_HY_EA.wo_ieg.h5ad")
rdata = read_h5ad("AIT21_HY_EA.wo_ieg.h5ad")

adata = anndata::concat(list(rdata,mdata,sdata), join='inner', merge='same')
dim(adata)
write_h5ad(adata, file="HY_EA.AIT21_Mul_Mfish.wo_ieg.h5ad")
rm(adata)

adata = anndata::concat(list(rdata,sdata), join='inner', merge='same')
dim(adata)   # expected 849,441 x 491
write_h5ad(adata, file="HY_EA.AIT21_Mfish.wo_ieg.h5ad")
rm(adata)
