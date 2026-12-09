# HY_EA_Rev_Fig_S12.R
# Supplementary Fig. 3: de novo clustering of HY-EA neurons in the behavior snRNA-seq dataset.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(sctransform)
library(cluster)
options(future.globals.maxSize =  100 * 1000 * 1024^2) # Sets the limit to 100GB, adjust as needed
library(clusterCrit)

genes.exclude = sort(unique(c(genes.IEGs, genes.sex, genes.qc)))
load("Neuron_F.HY_EA_AIT21_sct.rda")

####################################################################################
# all.genes = Features(Neuron_F.HY_EA)
Neuron_F.HY_EA <- FindVariableFeatures(Neuron_F.HY_EA, selection.method = 'vst', nfeatures = 6000)
hv.genes <- VariableFeatures(Neuron_F.HY_EA)
hv.genes <- setdiff(hv.genes, genes.exclude)

Neuron_F.HY_EA <- SCTransform(Neuron_F.HY_EA, 
                              residual.features = hv.genes,
                              vars.to.regress = c("nCount_RNA","percent.mt"), 
                              conserve.memory = TRUE,
                              verbose = TRUE)

DefaultAssay(Neuron_F.HY_EA) <- "SCT"
Neuron_F.HY_EA <- RunPCA(Neuron_F.HY_EA, npcs = 100, verbose = FALSE)
Neuron_F.HY_EA <- RunUMAP(Neuron_F.HY_EA, dims = 1:50, verbose = FALSE)
Neuron_F.HY_EA <- FindNeighbors(Neuron_F.HY_EA, dims = 1:50, verbose = FALSE)
save(Neuron_F.HY_EA, file = "Neuron_F.HY_EA_AIT21_sct.rda")

####################################################################################
# clustering resolution benchmarking
nsub = 300; sample_id.all = Cells(Neuron_F.HY_EA)
rf.cl = as.matrix(Neuron_F.HY_EA$rf_AIT21_cluster_id_label)
names(rf.cl) = sample_id.all
sub_sample = sample_cells(rf.cl, nsub, seed=1)
sdx = match(sub_sample,sample_id.all) 
temp.data <- subset(Neuron_F.HY_EA, cells = sample_id.all[sdx])
save(temp.data, file = "Neuron_F.HY_EA_AIT21_sct_sub.rda")

load("Neuron_F.HY_EA_AIT21_sct_sub.rda")
ind_res <- pracma::linspace(2,3,11)
name_res <- sprintf("%.1f", ind_res)
sil = matrix(0,nrow = length(ind_res), ncol = 3)
for (i in 1:length(ind_res)) {
  temp.data <- FindClusters(temp.data, resolution = ind_res[i], verbose = FALSE)
  temp.data[[paste0("Type_",name_res[i])]] <- Idents(temp.data)
  temp.cl = as.matrix(temp.data[[paste0("Type_",name_res[i])]])
  names(temp.cl) = Cells(temp.data)
  temp.df = temp.data@reductions$pca@cell.embeddings
  
  start_time <- Sys.time()
  tmp <- intCriteria(temp.df[,1:50],
                     as.integer(temp.cl),
                     c("Silhouette","Calinski_Harabasz","Dunn"))
  end_time <- Sys.time()
  time_taken <- end_time - start_time
  print(time_taken)
  
  sil[i,] <- c(tmp$silhouette,tmp$calinski_harabasz,tmp$dunn)
  write.csv(sil, file = paste0("csv/silhouette_new_",i,".csv"))
}

####################################################################################
Neuron_F.HY_EA <- FindClusters(Neuron_F.HY_EA, resolution = 2.1, verbose = FALSE)
Neuron_F.HY_EA[["Type_Seurat"]] <- Idents(Neuron_F.HY_EA)
DimPlot(Neuron_F.HY_EA, reduction = 'umap', label = T)
DimPlot(Neuron_F.HY_EA, reduction = 'umap')

Idents(Neuron_F.HY_EA) <- "Type_Seurat"
current.cluster.ids <- c(0:129)
new.cluster.ids <- c(1:130)
Neuron_F.HY_EA@active.ident <- plyr::mapvalues(x = Neuron_F.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
Neuron_F.HY_EA[["Type_Seurat_s"]] <- Idents(Neuron_F.HY_EA)
DimPlot(Neuron_F.HY_EA, reduction = 'umap', label = T)
DimPlot(Neuron_F.HY_EA, reduction = 'umap')

Idents(Neuron_F.HY_EA) <- "Exp_condition_F"
current.cluster.ids <- Behav.levels
new.cluster.ids <- c("Social.M","Social.M","Social.M","Social.F","Social.F","Fear","Fear",
                     "Feeding","Feeding","Feeding","Maternal","Maternal")
Neuron_F.HY_EA@active.ident <- plyr::mapvalues(x = Neuron_F.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
Neuron_F.HY_EA[["Exp_con_b"]] <- Idents(Neuron_F.HY_EA)

pred.source = Neuron_F.HY_EA@meta.data %>% 
  left_join(sup.df[,c("supertype_id_label", "supertype_id")], by=c("rf_AIT21_supertype_id_label"="supertype_id_label")) %>% 
  left_join(clus.df[,c("cluster_label", "cluster_id", "cl")], by=c("rf_AIT21_cluster_id_label"="cluster_label")) %>%
  select(rf_AIT21_supertype_id_label,supertype_id,cluster_id,Type_Seurat_s,cl)
rownames(pred.source) <- Cells(Neuron_F.HY_EA)

library(dittoSeq)
dittoBarPlot(Neuron_F.HY_EA, var = "Exp_con_b", group.by = "Type_Seurat",
             x.reorder = c(1,2,43,54,65,76,87,98,109,120,3,14,25,36:42,44:53,55:64,
                           66:75,77:86,88:97,99:108,110:119,121:130,4:13,15:24,26:35),
             x.labels = c(1:130))

####################################################################################
# confusion matrix
query.cl <- as.factor(pred.source$Type_Seurat_s)
names(query.cl) = rownames(pred.source)

ref.level='supertype'
ref.cl.df = cl.df.HY_EA

id_str = paste0(ref.level, "_id")
label_str = paste0(ref.level, "_label")
id_label_str = paste0(ref.level, "_id_label")

ref.cl = pred.source$cl
names(ref.cl) = rownames(pred.source)
fname.ref <- "rf_AIT21"

ref.cl.df = as.data.frame(ref.cl.df)
new.ref.cl = ref.cl.df[match(ref.cl, ref.cl.df$cl), id_str]
names(new.ref.cl) = names(ref.cl)

# cl.df = data.frame(cl=ref.cl.df[, id_str],
#                    cluster_label = ref.cl.df[, id_label_str])
cl.df = data.frame(cl=ref.cl.df[, id_str],
                   cluster_label = ref.cl.df[, id_str])
cl.df = unique(cl.df)
rownames(cl.df) = cl.df$cl
cm <- compare_annotate(query.cl, new.ref.cl, cl.df, 
                       rename=F, reorder=T, do.droplevels = TRUE)
library(RColorBrewer)
# myPalette <- colorRampPalette(brewer.pal(n=8, name = "Reds"))
# library(viridis)
# myPalette <- colorRampPalette(rev(viridis(8)))
# cm$g + scale_color_gradientn(colors = myPalette(100),limits = c(0,0.4),oob = scales::squish)
cm$g + ggplot2::geom_point(ggplot2::aes(size = Freq, color = jaccard)) +
  scale_color_gradient(low = "yellow", high = "darkblue",limits = c(0,0.4),oob = scales::squish)

ggsave(cm$g + scale_color_gradient(low = "yellow", high = "darkblue",limits = c(0,0.4),oob = scales::squish),
       file="confusion_matrix.pdf",height=15, width=9)


