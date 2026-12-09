# Behavior_snRNAseq_step_2_QC.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# This July version filtered the cells of the July step 1. The final QC is
# R/final_revision/1_data_prep/Step_2_HY_EA_Beh_snRNA-seq_QC_2nd_v2.R.
# Behavior + snRNA-seq pipeline, step 2: quality control and filtering.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

############################################################################################################
load("path/to/Cell_F.HY_EA_1_2024_02_15.rda")
# load("path/to/Cell_F.HY_EA_2_2024_02_15.rda")

Cell_F.HY_EA <- NormalizeData(Cell_F.HY_EA)
Cell_F.HY_EA <- FindVariableFeatures(Cell_F.HY_EA, selection.method = 'vst', nfeatures = 2000)

hv.genes <- VariableFeatures(Cell_F.HY_EA)
hv.genes <- setdiff(hv.genes, genes.sex)
hv.genes <- setdiff(hv.genes, genes.IEGs)

Cell_F.HY_EA <- ScaleData(Cell_F.HY_EA, features = hv.genes, vars.to.regress = "percent.mt")
Cell_F.HY_EA <- RunPCA(Cell_F.HY_EA, features = hv.genes, npcs = 100, ndims.print = 1:5, nfeatures.print = 5)

Cell_F.HY_EA <- RunUMAP(Cell_F.HY_EA, dims = 1:40)
Cell_F.HY_EA <- FindNeighbors(object = Cell_F.HY_EA, dims = 1:40)
Cell_F.HY_EA <- FindClusters(object = Cell_F.HY_EA, resolution = 1.0)
Cell_F.HY_EA[["Type.1_1.0"]] <- Idents(Cell_F.HY_EA)

# For Neurons only
Cell_F.HY_EA <- SetIdent(Cell_F.HY_EA, value = "Type.1_1.0")

#1 - Cell_F.HY_EA_1
current.cluster.ids <- c(0:78)
new.cluster.ids <- c("NN","NN","Neuron","NN","Neuron","Neuron","Neuron","Neuron","NN","Neuron",
                     "Neuron","NN","Neuron","Neuron","Neuron","Neuron","Neuron","NN","NN","Neuron",
                     "Neuron","Neuron","Neuron","Neuron","Neuron","Neuron","Neuron","Neuron","Neuron","LQ",
                     "Neuron","Neuron","NN","Neuron","Neuron","Neuron","NN","Neuron","NN","Neuron",
                     "NN","Neuron","NN","NN","Neuron","Neuron","Neuron","NN","NN","Doublet", 
                     "Neuron","Neuron","Neuron","Neuron","Neuron","Neuron","Doublet","Neuron","Neuron","Doublet",
                     "Neuron","Neuron","NN","Doublet","NN","Neuron","Doublet","LQ","Neuron","Neuron",
                     "Neuron","Neuron","NN","Neuron","Doublet","Neuron","Doublet","Doublet","Doublet")

#2 - Cell_F.HY_EA_2
current.cluster.ids <- c(0:82)
new.cluster.ids <- c("NN","NN","LQ","Neuron","NN","NN","Neuron","NN","Neuron","Neuron",
                     "Neuron","Neuron","Neuron","Neuron","Neuron","NN","Neuron","NN","Neuron","Neuron",
                     "Neuron","Neuron","Neuron","Neuron","Neuron","NN","Neuron","Neuron","NN","NN",
                     "Neuron","Neuron","Neuron","Neuron","Neuron","Neuron","NN","Neuron","Neuron","Neuron",
                     "NN","NN","Neuron","Neuron","Neuron","Neuron","NN","Neuron","Neuron","Neuron",
                     "NN","Neuron","Neuron","Doublet","Neuron","Neuron","NN","Neuron","Neuron","Neuron",
                     "Neuron","Neuron","Neuron","NN","NN","Neuron","Neuron","NN","Doublet","LQ",
                     "Doublet","Neuron","Doublet","Neuron","Neuron","Neuron","Neuron","Doublet","Doublet","Neuron",
                     "Doublet","Doublet","Neuron")

Cell_F.HY_EA@active.ident <- plyr::mapvalues(x = Cell_F.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
DimPlot(object = Cell_F.HY_EA, reduction = 'umap', pt.size = 0.2)

Cell_F.HY_EA[["Type.1_b"]] <- Idents(object = Cell_F.HY_EA)
Neuron.HY_EA <- subset(Cell_F.HY_EA, idents = "Neuron")
Neuron.HY_EA <- subset(x = Neuron.HY_EA, subset = nFeature_RNA > 2000)

#1 - Cell.HY_EA_1
save(Cell_F.HY_EA, file = "path/to/Cell_F.HY_EA_1_2024_02_15.rda")
save(Neuron.HY_EA, file = "path/to/Neuron.HY_EA_1_2024_02_15.rda")
NN.HY_EA_1 <- subset(Cell_F.HY_EA, subset = Type.1_b == "NN")

#2 - Cell_F.HY_EA_2
save(Cell_F.HY_EA, file = "path/to/Cell_F.HY_EA_2_2024_02_15.rda")
save(Neuron.HY_EA, file = "path/to/Neuron.HY_EA_2_2024_02_15.rda")
NN.HY_EA_2 <- subset(Cell_F.HY_EA, subset = Type.1_b == "NN")

NN.HY_EA <- merge(x = NN.HY_EA_1, y = NN.HY_EA_2)
save(NN.HY_EA, file = "path/to/NN.HY_EA_2024_02_15.rda")

############################################################################################################
# For Neurons only
load("path/to/Neuron.HY_EA_1_2024_02_15.rda")
# load("path/to/Neuron.HY_EA_2_2024_02_15.rda")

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
Neuron.HY_EA[["Type.2_2.0"]] <- Idents(Neuron.HY_EA)

Neuron.HY_EA$WB_class_b <- "Neuronal-F"
sdx = match(Neuron.HY_EA$WB_class_id,c(19:29),nomatch = 0)
Neuron.HY_EA$WB_class_b[sdx>0] <- "Neuronal-other"
sdx = match(Neuron.HY_EA$WB_class_id,c(30:34),nomatch = 0)
Neuron.HY_EA$WB_class_b[sdx>0] <- "NN"

Neuron.HY_EA <- SetIdent(Neuron.HY_EA, value = "roi")
current.cluster.ids <- c("Mouse Multiome HY-PAL - MEZ-PVZ-PVR-BST ant",
                         "Mouse Multiome HY-PAL - MEZ-PVZ-PVR-BST post",
                         "Mouse Multiome HY-STR - MEZ-PVZ-PVR-CEA-MEA ant",
                         "Mouse Multiome HY-STR - MEZ-PVZ-PVR-CEA-MEA post")
new.cluster.ids <- c("ROI-1","ROI-2","ROI-3","ROI-4")
Neuron.HY_EA@active.ident <- plyr::mapvalues(x = Neuron.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
Neuron.HY_EA[["roi_d"]] <- Idents(object = Neuron.HY_EA)

#1 - Neuron.HY_EA_1
save(Neuron.HY_EA, file = "path/to/Neuron.HY_EA_1_2024_02_15.rda")
#2 - Neuron.HY_EA_2
# save(Neuron.HY_EA, file = "path/to/Neuron.HY_EA_2_2024_02_15.rda")

#1 - Neuron.HY_EA_1
load("path/to/Neuron.HY_EA_1_2024_02_15.rda")
bad_cl <- c()
ind_cl <- setdiff(c(0:104),bad_cl)
Neuron.HY_EA <- SetIdent(Neuron.HY_EA, value = "Type.2_2.0")
Neuron.HY_EA <- subset(Neuron.HY_EA, idents = ind_cl)
Neuron.HY_EA <- subset(Neuron.HY_EA, subset = WB_avg.cor > 0.5)
Neuron.HY_EA <- SetIdent(Neuron.HY_EA, value = "WB_class_id")
Neuron_F.HY_EA_1 <- subset(Neuron.HY_EA, idents = select.class.HY_EA)

#2 - Neuron.HY_EA_2
load("path/to/Neuron.HY_EA_2_2024_02_15.rda")
bad_cl <- c(85,109)
ind_cl <- setdiff(c(0:110),bad_cl)
Neuron.HY_EA <- SetIdent(Neuron.HY_EA, value = "Type.2_2.0")
Neuron.HY_EA <- subset(Neuron.HY_EA, idents = ind_cl)
Neuron.HY_EA <- subset(Neuron.HY_EA, subset = WB_avg.cor > 0.5)
Neuron.HY_EA <- SetIdent(Neuron.HY_EA, value = "WB_class_id")
Neuron_F.HY_EA_2 <- subset(Neuron.HY_EA, idents = select.class.HY_EA)

Neuron_F.HY_EA <- merge(x = Neuron_F.HY_EA_1, y = Neuron_F.HY_EA_2)
save(Neuron_F.HY_EA, file = "path/to/Neuron_F.HY_EA_AIT21.rda")

###########################################################################################
# Non-Neuronal
load("path/to/NN.HY_EA_2024_02_15.rda")

NN.HY_EA <- NormalizeData(NN.HY_EA)
NN.HY_EA <- FindVariableFeatures(NN.HY_EA, selection.method = 'vst', nfeatures = 2000)

hv.genes <- VariableFeatures(NN.HY_EA)
hv.genes <- setdiff(hv.genes, genes.sex)
hv.genes <- setdiff(hv.genes, genes.IEGs)

NN.HY_EA <- ScaleData(NN.HY_EA, features = hv.genes, vars.to.regress = "percent.mt")
NN.HY_EA <- RunPCA(NN.HY_EA, features = hv.genes, npcs = 100)

NN.HY_EA <- RunUMAP(NN.HY_EA, dims = 1:40)
NN.HY_EA <- FindNeighbors(NN.HY_EA, dims = 1:40)
NN.HY_EA <- FindClusters(NN.HY_EA, resolution = 2)
NN.HY_EA[["Type.2_2.0"]] <- Idents(NN.HY_EA)

select.class.NN <- as.numeric(c(30:34)) 
sdx = match(NN.HY_EA$WB_class_id,select.class.NN)
NN.HY_EA$WB_class_b <- "NN"
NN.HY_EA$WB_class_b[is.na(sdx)] <- "Neuronal"

bad_cl <- c(24,34,35,44,47,51,52,57,58,59)
ind_cl <- setdiff(c(0:61),bad_cl)

NN.HY_EA <- SetIdent(NN.HY_EA, value = "Type.2_2.0")
NN_F.HY_EA <- subset(NN.HY_EA, idents = ind_cl)
NN_F.HY_EA <- subset(NN_F.HY_EA, subset = WB_avg.cor > 0.5)
NN_F.HY_EA <- SetIdent(NN_F.HY_EA, value = 'WB_class_id')
NN_F.HY_EA <- subset(NN_F.HY_EA, idents = select.class.NN)

NN_F.HY_EA <- SetIdent(NN_F.HY_EA, value = "roi")
current.cluster.ids <- c("Mouse Multiome HY-PAL - MEZ-PVZ-PVR-BST ant",
                         "Mouse Multiome HY-PAL - MEZ-PVZ-PVR-BST post",
                         "Mouse Multiome HY-STR - MEZ-PVZ-PVR-CEA-MEA ant",
                         "Mouse Multiome HY-STR - MEZ-PVZ-PVR-CEA-MEA post")
new.cluster.ids <- c("ROI-1","ROI-2","ROI-3","ROI-4")
NN_F.HY_EA@active.ident <- plyr::mapvalues(x = NN_F.HY_EA@active.ident, from = current.cluster.ids, to = new.cluster.ids)
NN_F.HY_EA[["roi_d"]] <- Idents(object = NN_F.HY_EA)

save(NN_F.HY_EA, file = "path/to/NN_F.HY_EA_AIT21.rda")
