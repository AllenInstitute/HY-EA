# Case #1: HY-PAL (anterior)   [NOTE: run once per case, with that case's lines here, at lines 111-115 and at lines 127-133; see README]
fname_pre <- "ant"; ind_order <- c(1,2,13,24,35,46,57,68,79,88,3:12,14:23,25:34,36:45,47:56,58:67,69:78,80:87)

# Case #2: HY-STR (posterior)
fname_pre <- "pos"; ind_order <- c(1,2,13,24,35,46,57,68,79,90,3:12,14:23,25:34,36:45,47:56,58:67,69:78,80:89,91:94)

type.res <- c("Type.1_1.0")
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell_F.HY_EA_",fname_pre,".rda"))
Cell_F.HY_EA <- SetIdent(object = Cell_F.HY_EA, value = 'load_name')
levels(Cell_F.HY_EA) <- sort(levels(Cell_F.HY_EA))
VlnPlot(Cell_F.HY_EA, features = c("percent.mt"), ncol = 1, pt.size = 0, y.max = 10) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("nCount_RNA"), ncol = 1, pt.size = 0, y.max = 100000) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("nFeature_RNA"), ncol = 1, pt.size = 0) + NoLegend()

Cell_F.HY_EA <- NormalizeData(Cell_F.HY_EA)
Cell_F.HY_EA <- FindVariableFeatures(Cell_F.HY_EA, selection.method = 'vst', nfeatures = 2000)

hv.genes <- VariableFeatures(Cell_F.HY_EA)
hv.genes <- setdiff(hv.genes, genes.sex)
hv.genes <- setdiff(hv.genes, genes.IEGs)

Cell_F.HY_EA <- ScaleData(Cell_F.HY_EA, features = hv.genes, vars.to.regress = "percent.mt")
Cell_F.HY_EA <- RunPCA(Cell_F.HY_EA, features = hv.genes, npcs = 100, ndims.print = 1:5, nfeatures.print = 5)
# DimPlot(Cell_F.HY_EA, reduction = "pca")
# ElbowPlot(Cell_F.HY_EA, ndims = 50)

Cell_F.HY_EA <- RunUMAP(Cell_F.HY_EA, dims = 1:40)
Cell_F.HY_EA <- FindNeighbors(object = Cell_F.HY_EA, dims = 1:40)
Cell_F.HY_EA <- FindClusters(object = Cell_F.HY_EA, resolution = 1.0)
Cell_F.HY_EA[[type.res]] <- Idents(Cell_F.HY_EA)
save(Cell_F.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell_F.HY_EA_",fname_pre,".rda"))

Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = type.res)
DimPlot(Cell_F.HY_EA, reduction = 'umap', label = T)
DimPlot(Cell_F.HY_EA, reduction = 'umap')

Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = "roi_d")
DimPlot(Cell_F.HY_EA, reduction = 'umap')

Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = "Exp_condition_F")
DimPlot(Cell_F.HY_EA, reduction = 'umap')

Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = "HANN_AIT21_class_id_label")
levels(Cell_F.HY_EA) <- sort(levels(Cell_F.HY_EA))
DimPlot(Cell_F.HY_EA, reduction = 'umap')

n = 0.2
FeaturePlot(Cell_F.HY_EA, features = c("Myl9"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n) + NoAxes()
FeaturePlot(Cell_F.HY_EA, features = c("Pdgfra"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n) + NoAxes()
FeaturePlot(Cell_F.HY_EA, features = c("Gja1"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n) + NoAxes()
FeaturePlot(Cell_F.HY_EA, features = c("Opalin"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n) + NoAxes()
FeaturePlot(Cell_F.HY_EA, features = c("C1qc"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n) + NoAxes()
FeaturePlot(Cell_F.HY_EA, features = c("Cldn5"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n) + NoAxes()
FeaturePlot(Cell_F.HY_EA, features = c("Stmn2"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n) + NoAxes()
# FeaturePlot(Cell_F.HY_EA, features = c("Ndrg4"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n) + NoAxes()

# FeaturePlot(Cell_F.HY_EA, features = c("nFeature_RNA"),cols = c("lightgrey", "red"), reduction = "tsne", pt.size = n)
# FeaturePlot(Cell_F.HY_EA, features = c("nFeature_RNA"),cols = c("lightgrey", "red"), reduction = "umap", pt.size = n)

m <- 0
Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = type.res)
VlnPlot(Cell_F.HY_EA, features = c("doublet_score"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("Myl9"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("Pdgfra"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("Gja1"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("Opalin"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("C1qc"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("Cldn5"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("Stmn2"), pt.size = m) + NoLegend()

VlnPlot(Cell_F.HY_EA, features = c("percent.mt"), pt.size = m, y.max = 10) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("nCount_RNA"), pt.size = m, y.max = 100000) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("nFeature_RNA"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("HANN_AIT21_avg.cor"), pt.size = m) + NoLegend()
VlnPlot(Cell_F.HY_EA, features = c("qc.score"), pt.size = m) + NoLegend()

dittoBarPlot(object = Cell_F.HY_EA, var = "HANN_AIT21_class_b", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = Cell_F.HY_EA, var = "HANN_AIT21_class_id", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = Cell_F.HY_EA, var = "load_name", group.by = type.res,
             x.reorder = ind_order) + NoLegend()

Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = type.res)
current.cluster.ids <- as.numeric(levels(Cell_F.HY_EA))
new.cluster.ids <- matrix(0,nrow = 1, ncol = length(current.cluster.ids))
class.ent <- matrix(0,nrow = 1, ncol = length(current.cluster.ids))
ind_N <- which(Cell_F.HY_EA$HANN_AIT21_class_b == "Neuron")
ind_NN <- which(Cell_F.HY_EA$HANN_AIT21_class_b == "NN")
for (i in 1:length(current.cluster.ids)) {
  ind_cl = which(Cell_F.HY_EA@active.ident == current.cluster.ids[i])
  num_cl = length(ind_cl)
  ind_cell = intersect(ind_cl,ind_N)
  if (length(ind_cell)>0.5*num_cl) {
    new.cluster.ids[i] <- "Neuron"
  } else {
    new.cluster.ids[i] <- "NN"
  } 
  tmp <- table(Cell_F.HY_EA$HANN_AIT21_class_id[ind_cl])/num_cl
  class.ent[i] = sum(-tmp*log(tmp))
}

max(class.ent)
hist(class.ent,seq(0, 3.0, by=.1))
which(class.ent>1.25)
ind_cell <- which(Cell_F.HY_EA@meta.data[type.res] == c(93))
table(Cell_F.HY_EA$HANN_AIT21_class_id_label[ind_cell])
table(Cell_F.HY_EA$HANN_AIT21_subclass_id_label[ind_cell])
table(Cell_F.HY_EA$roi_d[ind_cell])

# Case #1: HY-PAL (anterior)
ind_bad <- c(62,70,73,74,76,78,79,80,86)

# Case #2: HY-STR (posterior)
ind_bad <- c(51,62,64,68,71,74,78,81,84,85,86,88,90,93)

new.cluster.ids[ind_bad+1] <- "LQ/doublet"

Cell_F.HY_EA@active.ident <- plyr::mapvalues(x = Cell_F.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
Cell_F.HY_EA[["Type.1_b"]] <- Idents(object = Cell_F.HY_EA)
Idents(Cell_F.HY_EA) <- "Type.1_b"
DimPlot(object = Cell_F.HY_EA, reduction = 'umap')

save(Cell_F.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Cell_F.HY_EA_",fname_pre,".rda"))
Cell_F.HY_EA[["Type.1_b"]] <- Idents(object = Cell_F.HY_EA)

# Case #1: HY-PAL (anterior)   [NOTE: uncomment lines 128-129 in the Case #1 pass, which ends here; lines 135 and 141 merge the two cases]
# Neuron.HY_EA_1 <- subset(Cell_F.HY_EA, subset = Type.1_b == "Neuron")
# NN.HY_EA_1 <- subset(Cell_F.HY_EA, subset = Type.1_b == "NN")

# Case #2: HY-STR (posterior)
Neuron.HY_EA_2 <- subset(Cell_F.HY_EA, subset = Type.1_b == "Neuron")
NN.HY_EA_2 <- subset(Cell_F.HY_EA, subset = Type.1_b == "NN")

Neuron.HY_EA <- merge(x = Neuron.HY_EA_1, y = Neuron.HY_EA_2)
ncol(Neuron.HY_EA)
Neuron.HY_EA <- subset(x = Neuron.HY_EA, subset = nFeature_RNA > 2000)
ncol(Neuron.HY_EA)
save(Neuron.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron.HY_EA.rda"))

NN.HY_EA <- merge(x = NN.HY_EA_1, y = NN.HY_EA_2)
save(NN.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN.HY_EA.rda"))

############################################################################################################
# For Neurons only
load(paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron.HY_EA.rda"))
type.res <- c("Type.2_2.0")
ind_order <- c(1,2,57,68,79,90,101,112,123,134,3,14,25,36,47,52:56,
               58:67,69:78,80:89,91:100,102:111,113:122,124:133,135:144,4:13,15:24,26:35,37:46,48:51)

Neuron.HY_EA <- SetIdent(object = Neuron.HY_EA, value = 'load_name')
levels(Neuron.HY_EA) <- sort(levels(Neuron.HY_EA))
VlnPlot(Neuron.HY_EA, features = c("percent.mt"), ncol = 1, pt.size = 0, y.max = 10) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("nCount_RNA"), ncol = 1, pt.size = 0, y.max = 100000) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("nFeature_RNA"), ncol = 1, pt.size = 0) + NoLegend()

Neuron.HY_EA <- NormalizeData(Neuron.HY_EA)
Neuron.HY_EA <- FindVariableFeatures(Neuron.HY_EA, selection.method = 'vst', nfeatures = 2000)

hv.genes <- VariableFeatures(Neuron.HY_EA)
hv.genes <- setdiff(hv.genes, genes.sex)
hv.genes <- setdiff(hv.genes, genes.IEGs)

Neuron.HY_EA <- ScaleData(Neuron.HY_EA, features = hv.genes, vars.to.regress = "percent.mt")
Neuron.HY_EA <- RunPCA(Neuron.HY_EA, features = hv.genes, npcs = 100)
DimPlot(Neuron.HY_EA, reduction = "pca")
ElbowPlot(object = Neuron.HY_EA, ndims = 50)

Neuron.HY_EA <- RunUMAP(Neuron.HY_EA, dims = 1:40)
Neuron.HY_EA <- FindNeighbors(Neuron.HY_EA, dims = 1:40)
Neuron.HY_EA <- FindClusters(Neuron.HY_EA, resolution = 2)
Neuron.HY_EA[[type.res]] <- Idents(Neuron.HY_EA)

save(Neuron.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron.HY_EA.rda"))

Neuron.HY_EA <- SetIdent(Neuron.HY_EA, value = type.res)
DimPlot(object = Neuron.HY_EA, reduction = 'umap', label = T)
DimPlot(object = Neuron.HY_EA, reduction = 'umap')

Neuron.HY_EA <- SetIdent(object = Neuron.HY_EA, value = "roi_d")
DimPlot(object = Neuron.HY_EA, reduction = 'umap')

Neuron.HY_EA <- SetIdent(object = Neuron.HY_EA, value = "Exp_condition_F")
DimPlot(object = Neuron.HY_EA, reduction = 'umap')

Neuron.HY_EA <- SetIdent(object = Neuron.HY_EA, value = "HANN_AIT21_class_id_label")
levels(Neuron.HY_EA) <- sort(levels(Neuron.HY_EA))
DimPlot(object = Neuron.HY_EA, reduction = 'umap')

m <- 0
Neuron.HY_EA <- SetIdent(Neuron.HY_EA, value = type.res)
VlnPlot(Neuron.HY_EA, features = c("doublet_score"), pt.size = m) + NoLegend()
# VlnPlot(Neuron.HY_EA, features = c("Malat1"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("Myl9"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("Pdgfra"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("Gja1"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("Opalin"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("C1qc"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("Cldn5"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("Stmn2"), pt.size = m) + NoLegend()

VlnPlot(Neuron.HY_EA, features = c("percent.mt"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("nCount_RNA"), pt.size = m, y.max = 100000) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("nFeature_RNA"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("HANN_AIT21_avg.cor"), pt.size = m) + NoLegend()
VlnPlot(Neuron.HY_EA, features = c("qc.score"), pt.size = m) + NoLegend()

sdx <- match(Neuron.HY_EA$HANN_AIT21_cluster_id,cl.df$cluster_id) #which(is.na(sdx)==T)
Neuron.HY_EA$nt_type_label <- cl.df$nt_type_label[sdx]

dittoBarPlot(object = Neuron.HY_EA, var = "HANN_AIT21_class_b", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = Neuron.HY_EA, var = "nt_type_label", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = Neuron.HY_EA, var = "HANN_AIT21_class_id", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = Neuron.HY_EA, var = "load_name", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = Neuron.HY_EA, var = "Exp_condition_F", group.by = type.res,
             x.reorder = ind_order) + NoLegend()

Neuron.HY_EA <- SetIdent(Neuron.HY_EA, value = type.res)
current.cluster.ids <- as.numeric(levels(Neuron.HY_EA))
N_ent <- matrix(0,nrow = length(current.cluster.ids), ncol = 1)
for (i in 1:length(current.cluster.ids)) {
  ind_cl = which(Neuron.HY_EA@active.ident == current.cluster.ids[i])
  # table(Neuron.HY_EA$HANN_AIT21_class_id_label[ind_cl])
  # table(Neuron.HY_EA$load_name[ind_cl])
  tmp <- table(Neuron.HY_EA$HANN_AIT21_class_id[ind_cl])
  tmp.p <- prop.table(tmp)
  N_ent[i] <- sum(tmp.p*log(1/tmp.p))
}
max(N_ent)
hist(N_ent,seq(0, 3, by=.1))
which(N_ent>1.0)

ind_cell <- which(Neuron.HY_EA@meta.data[,type.res] == c(135))
table(Neuron.HY_EA$HANN_AIT21_class_id_label[ind_cell])
table(Neuron.HY_EA$nt_type_label[ind_cell])
table(Neuron.HY_EA$HANN_AIT21_subclass_id_label[ind_cell])
table(Neuron.HY_EA$Exp_condition_F[ind_cell])
# table(Neuron.HY_EA$load_name[ind_cell])
# table(Neuron.HY_EA$roi_d[ind_cell])

bad_cl <- c(18,123,137,138,139,143)
new.cluster.ids <- matrix("QC-passed",nrow = 1, ncol = length(current.cluster.ids))
new.cluster.ids[bad_cl+1] <- "LQ"

Idents(Neuron.HY_EA) <- type.res
Neuron.HY_EA@active.ident <- plyr::mapvalues(x = Neuron.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
Neuron.HY_EA[["Type.2_b"]] <- Idents(object = Neuron.HY_EA)
DimPlot(object = Neuron.HY_EA, reduction = 'umap')

Idents(Neuron.HY_EA) <- "Type.2_b"
table(Neuron.HY_EA$Type.2_b)
Neuron_F.HY_EA <- subset(Neuron.HY_EA, idents = "QC-passed")
ncol(Neuron_F.HY_EA); table(Neuron.HY_EA$Exp_condition_F); #table(Neuron_F.HY_EA$load_name)
Neuron_F.HY_EA <- subset(Neuron_F.HY_EA, subset = HANN_AIT21_avg.cor > 0.5)
Idents(Neuron_F.HY_EA) <- "HANN_AIT21_class_id"
Neuron_F.other <- subset(Neuron_F.HY_EA,
                         idents = setdiff(levels(Neuron_F.HY_EA),union(select.class.HY_EA,c(30:34))))
Neuron_F.HY_EA <- subset(Neuron_F.HY_EA, idents = select.class.HY_EA)
ncol(Neuron_F.HY_EA); table(Neuron.HY_EA$Exp_condition_F); #table(Neuron_F.HY_EA$load_name)
ncol(Neuron_F.other); table(Neuron_F.other$Exp_condition_F)

save(Neuron_F.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_F.HY_EA.rda"))
Neuron_F.other <- JoinLayers(Neuron_F.other)
save(Neuron_F.other, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron_F.other.rda"))
save(Neuron.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/Neuron.HY_EA.rda"))

###########################################################################################
# Non-Neuronal
load(file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN.HY_EA.rda"))
type.res <- c("Type.2_2.0")
ind_order <- c(1,2,13,24,35,46,57,61,62,63,3:12,14:23,25:34,36:45,47:56,58:60)

NN.HY_EA <- SetIdent(object = NN.HY_EA, value = 'load_name')
levels(NN.HY_EA) <- sort(levels(NN.HY_EA))
VlnPlot(NN.HY_EA, features = c("percent.mt"), ncol = 1, pt.size = 0, y.max = 10) + NoLegend()
VlnPlot(NN.HY_EA, features = c("nCount_RNA"), ncol = 1, pt.size = 0, y.max = 100000) + NoLegend()
VlnPlot(NN.HY_EA, features = c("nFeature_RNA"), ncol = 1, pt.size = 0) + NoLegend()

NN.HY_EA <- NormalizeData(NN.HY_EA)
NN.HY_EA <- FindVariableFeatures(NN.HY_EA, selection.method = 'vst', nfeatures = 2000)

hv.genes <- VariableFeatures(NN.HY_EA)
hv.genes <- setdiff(hv.genes, genes.sex)
hv.genes <- setdiff(hv.genes, genes.IEGs)

NN.HY_EA <- ScaleData(NN.HY_EA, features = hv.genes, vars.to.regress = "percent.mt")
NN.HY_EA <- RunPCA(NN.HY_EA, features = hv.genes, npcs = 100)
DimPlot(NN.HY_EA, reduction = "pca") + NoLegend()
ElbowPlot(object = NN.HY_EA, ndims = 50)

NN.HY_EA <- RunUMAP(NN.HY_EA, dims = 1:40)
NN.HY_EA <- FindNeighbors(NN.HY_EA, dims = 1:40)
NN.HY_EA <- FindClusters(NN.HY_EA, resolution = 2)
NN.HY_EA[[type.res]] <- Idents(NN.HY_EA)

save(NN.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN.HY_EA.rda"))

NN.HY_EA <- SetIdent(NN.HY_EA, value = type.res)
DimPlot(object = NN.HY_EA, reduction = 'umap', label = T)
# DimPlot(object = NN.HY_EA, reduction = 'umap')

NN.HY_EA <- SetIdent(object = NN.HY_EA, value = "roi_d")
DimPlot(object = NN.HY_EA, reduction = 'umap')

NN.HY_EA <- SetIdent(object = NN.HY_EA, value = "Exp_condition_F")
DimPlot(object = NN.HY_EA, reduction = 'umap')

NN.HY_EA <- SetIdent(object = NN.HY_EA, value = "HANN_AIT21_class_id_label")
levels(NN.HY_EA) <- sort(levels(NN.HY_EA))
DimPlot(object = NN.HY_EA, reduction = 'umap')

m <- 0
NN.HY_EA <- SetIdent(NN.HY_EA, value = type.res)
VlnPlot(NN.HY_EA, features = c("doublet_score"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("Myl9"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("Pdgfra"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("Gja1"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("Opalin"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("C1qc"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("Cldn5"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("Stmn2"), pt.size = m) + NoLegend()

VlnPlot(NN.HY_EA, features = c("percent.mt"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("nCount_RNA"), pt.size = m, y.max = 100000) + NoLegend()
VlnPlot(NN.HY_EA, features = c("nFeature_RNA"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("HANN_AIT21_avg.cor"), pt.size = m) + NoLegend()
VlnPlot(NN.HY_EA, features = c("qc.score"), pt.size = m) + NoLegend()

dittoBarPlot(object = NN.HY_EA, var = "HANN_AIT21_class_b", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = NN.HY_EA, var = "load_name", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = NN.HY_EA, var = "HANN_AIT21_class_id", group.by = type.res,
             x.reorder = ind_order) + NoLegend()
dittoBarPlot(object = NN.HY_EA, var = "roi_d", group.by = type.res,
             x.reorder = ind_order) + NoLegend()

NN.HY_EA <- SetIdent(NN.HY_EA, value = type.res)
current.cluster.ids <- as.numeric(levels(NN.HY_EA))
N_ent <- matrix(0,nrow = length(current.cluster.ids), ncol = 1)
for (i in 1:length(current.cluster.ids)) {
  ind_cl = which(NN.HY_EA@active.ident == current.cluster.ids[i])
  # table(NN.HY_EA$HANN_AIT21_class_id_label[ind_cl])
  # table(NN.HY_EA$load_name[ind_cl])
  tmp <- table(NN.HY_EA$HANN_AIT21_class_id[ind_cl])
  tmp.p <- prop.table(tmp)
  N_ent[i] <- sum(tmp.p*log(1/tmp.p))
}
max(N_ent)
hist(N_ent,seq(0, 3, by=.1))
which(N_ent>1.5)

ind_cell <- which(NN.HY_EA@meta.data[,type.res] == c(63))
table(NN.HY_EA$HANN_AIT21_class_id_label[ind_cell])
table(NN.HY_EA$HANN_AIT21_subclass_id_label[ind_cell])
# table(NN.HY_EA$roi_d[ind_cell])
# table(NN.HY_EA$load_name[ind_cell])
table(NN.HY_EA$HANN_AIT21_subclass_id_label)

bad_cl <- c(35,37,39,46,49,52,54,56,62,53,59,60,61)
new.cluster.ids <- matrix("QC-passed",nrow = 1, ncol = length(current.cluster.ids))
new.cluster.ids[bad_cl+1] <- "LQ"

Idents(NN.HY_EA) <- type.res
NN.HY_EA@active.ident <- plyr::mapvalues(x = NN.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
NN.HY_EA[["Type.2_b"]] <- Idents(object = NN.HY_EA)
DimPlot(object = NN.HY_EA, reduction = 'umap')

Idents(NN.HY_EA) <- "Type.2_b"
table(NN.HY_EA$Type.2_b)
NN_F.HY_EA <- subset(NN.HY_EA, idents = "QC-passed")
ncol(NN_F.HY_EA); table(NN.HY_EA$Exp_condition_F); table(NN_F.HY_EA$load_name)
NN_F.HY_EA <- subset(NN_F.HY_EA, subset = HANN_AIT21_avg.cor > 0.5)
Idents(NN_F.HY_EA) <- "HANN_AIT21_class_id"
NN_F.HY_EA <- subset(NN_F.HY_EA, idents = select.class.NN)
ncol(NN_F.HY_EA); table(NN.HY_EA$Exp_condition_F); table(NN_F.HY_EA$load_name)

save(NN.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN.HY_EA.rda"))
save(NN_F.HY_EA, file = paste0(fpath_out_new,"/Data/behavior_snRNA-seq/NN_F.HY_EA.rda"))
