# gaba_glut_analysis.R
# Figure 5a-b and the Jaccard-Louvain groups of glutamatergic-GABAergic cluster pairs (Fig. 5d-e, ED Fig. 19):
#   Pearson correlation of cluster-mean expression of the TF markers between glutamatergic and GABAergic
#   clusters (5a heatmap, max.cor per cluster), max.cor on MERFISH sections (5b), pairs with r >= 0.93 ->
#   Jaccard similarity graph -> Louvain clustering (resolution 1); saves cross.class.cor.df.rda.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types". Written by a co-author.
# Computed at the whole-brain level (all GABAergic and glutamatergic clusters); the figures highlight HY-EA.
# Then run UMAP_constellation.R (Fig. 5d-e) and plot_merfish.R (ED Fig. 19).
# Run lines 1-105 of R/final_revision/Step_0_Initialization.R first (sets fpath_WB, fpath_R, ssw, ssr).
# Needs scrattch.bigcat (jaccard) and the third_party/scrattch.bigcat helpers (jet.colors, plot_sections);
# fpath_bigcat points to that folder (Step_0).
# External data paths appear as placeholders ("path/to/...") or Step_0 variables.
library(scrattch.bigcat)
library(dplyr)
library(data.table)
library(arrow)
source(file.path(fpath_bigcat, "reduceDimension_plot.R"))   # NOTE: was the co-author's scrattch.bigcat copy; repo: third_party/scrattch.bigcat (GPL-3)
# (script.d: folder of merfish_plot.R; the repo copy is third_party/scrattch.bigcat/merfish_plot.R)
d = fpath_WB   # NOTE: AIT21 whole-mouse-brain files: cl.means.v3.rda, tf.markers.rda, anno.df.v9.parquet, atlas_brain_638850.meta.rda
source(file.path(fpath_bigcat, "merfish_plot.R"))
tmp=load(file.path(d, "cl.means.v3.rda"))
# tmp=load(file.path(d, "select.markers.rda"))   # not used below
tmp=load(file.path(d, "tf.markers.rda"))

library(googlesheets4)
tmp=googlesheets4::gs4_deauth()
cl.df = read_sheet(ssw, sheet="cl.df.v9_230722")   # ssw: AIT21 taxonomy sheet (Step_0)
region.df = read_sheet(ssr, sheet="Region")          # ssr: AIT21 colour-palette sheet (Step_0)
cl.color.df = read_sheet(ssr, sheet="clusters")
cl.color = with(cl.color.df, setNames(cluster_color,cluster_label))
class.color.df = read_sheet(ssr, sheet="classes")
class.color= with(class.color.df, setNames(class_color, class_label))
subclass.color.df = read_sheet(ssr, sheet="subclasses")

anno.df=read_parquet(file.path(d, "anno.df.v9.parquet"))
anno.df = anno.df %>% left_join(region.df[,c("region_label","broad_region")])
cl = with(anno.df, setNames(cl, sample_id))
#load(file.path(d, "anno.df.rda"))
cl.region = anno.df %>% group_by(cl) %>% summarize(max.broad.region=names(which.max(table(broad_region))))
cl.df = cl.df %>% left_join(cl.region)


cl.gaba = cl.df %>% filter(nt_type_label %in% c("GABA","GABA-Glyc")) %>% pull(cl)
cl.glut = cl.df %>% filter(nt_type_label %in% c("Glut")) %>% pull(cl)
cl.gaba = cl.gaba[cl.gaba %in% colnames(cl.means)]
cl.glut = cl.glut[cl.glut %in% colnames(cl.means)]

tmp.cl = c(cl.glut, cl.gaba)
cl.tf.cor =  cor(cl.means[tf.markers, tmp.cl], cl.means[tf.markers, tmp.cl])
tmp.cor = cl.tf.cor[,cl.glut]
cl.glut.ord = labels(as.dendrogram(hclust(dist(t(tmp.cor)),method="average")))
tmp.cor = cl.tf.cor[,cl.gaba]
cl.gaba.ord = labels(as.dendrogram(hclust(dist(t(tmp.cor)),method="average")))

col.df = cl.df[,c("cl","nt_type_label","class_id_label","subclass_id_label","max.broad.region")] %>% filter(cl %in% tmp.cl)
ord = match(col.df$cl, c(cl.glut.ord, cl.gaba.ord))
col.df$ord = ord
col.df = col.df %>% arrange(class_id_label,ord)

cl.gaba = col.df %>% filter(nt_type_label %in% c("GABA","GABA-Glyc")) %>% pull(cl)
cl.glut = col.df %>% filter(nt_type_label %in% c("Glut")) %>% pull(cl)
broad.region.df = region.df %>% select(broad_region_color, broad_region) %>% distinct()

library(pheatmap)
glut.cross.class.max.cor =apply(cl.tf.cor[cl.glut, cl.gaba], 1, max)
gaba.cross.class.max.cor =apply(cl.tf.cor[cl.glut, cl.gaba], 2, max)
cross.class.max.cor = c(glut.cross.class.max.cor, gaba.cross.class.max.cor)
cross.class.max.cor.df = data.frame(cl=names(cross.class.max.cor), max.cor=cross.class.max.cor)
breaks = c(0,seq(0.75, 0.98, length.out=99), 1)
cross.class.max.cor.df$max.cor.bin = cut(cross.class.max.cor.df$max.cor,breaks)
max.cor.col = setNames(jet.colors(100), levels(cross.class.max.cor.df$max.cor.bin))
cross.class.max.cor.df = cross.class.max.cor.df %>% left_join(cl.df[,c("cl","cluster_id_label")])
col.df = as.data.frame(col.df %>% left_join(cross.class.max.cor.df))
row.names(col.df)=col.df$cl
tmp.cor = cl.tf.cor[cl.gaba, cl.glut]
tmp.cor[tmp.cor<0.6]=0.6

cols = c("class_id_label","max.broad.region", "max.cor.bin")
tmp.colors = list(class_id_label=with(class.color.df, setNames(class_color, class_id_label)) , subclass_id_label=with(subclass.color.df,setNames(subclass_color, subclass_id_label)),max.broad.region = with(broad.region.df, setNames(broad_region_color, broad_region)), max.cor.bin= max.cor.col)
tmp.cor[tmp.cor < 0.6]=0.6

pdf("cl.cross.tf.new2.pdf",height=15, width=16)
pheatmap(tmp.cor, breaks=breaks, color=jet.colors(100),annotation_row=col.df[cl.gaba,cols], cluster_rows=FALSE, cluster_cols=FALSE, annotation_col=col.df[cl.glut,cols], annotation_colors=tmp.colors, legend=FALSE,show_rownames=FALSE, show_colnames=FALSE)
dev.off()

png("cl.cross.tf.new.png",height=500, width=550,units="px")
pheatmap(tmp.cor, breaks=breaks, color=jet.colors(100),annotation_row=col.df[cl.gaba,cols], cluster_rows=FALSE, cluster_cols=FALSE, annotation_col=col.df[cl.glut,cols], annotation_colors=tmp.colors, legend=FALSE,show_rownames=FALSE, show_colnames=FALSE, fontsize=8)
dev.off()

tmp=load(file.path(d,"atlas_brain_638850.meta.rda"))
merfish.anno=meta
tmp.anno = merfish.anno %>% left_join(cross.class.max.cor.df,by="cl")

max.cor.col["NA"] = "gray90"
fg.cells= tmp.anno %>% filter(!is.na(max.cor)) %>% pull(cell_id)
gaba.glut.sections= c("1199651066","1199651042","1199651036", "1199651005","1199650975")

# (helpers already sourced at the top)


pdf("gaba.glut.max.cor.pdf",height=18, width=6)
plot_sections(tmp.anno, meta.f="max.cor.bin", meta.col=max.cor.col, select.cells=fg.cells, sections=gaba.glut.sections, fg.alpha=0.5, fg.cex=0.25, bg.cex=0.03, bg.alpha=0.1, ncol=1,raster=TRUE)
dev.off()


tmp.cor = cl.tf.cor
tmp.cor[tmp.cor < 0.93] = 0
tmp.cor[tmp.cor >= 0.93] = 1
tmp.cor[cl.glut,cl.glut]=0
tmp.cor[cl.gaba,cl.gaba]=0
diag(tmp.cor) = 1
tmp.jaccard = jaccard(tmp.cor)
jaccard.gr <- igraph::graph.adjacency(tmp.jaccard, mode = "undirected", 
                                      weighted = TRUE)
louvain.result <- igraph::cluster_louvain(jaccard.gr, resolution=1)   # NOTE: no seed was set; Louvain group numbers can differ between runs
cl.group <- data.frame(group=louvain.result$membership, cl=row.names(tmp.cor))
cl.group[cl.group$cl=="1949","group"]=cl.group[cl.group$cl=="1958","group"]   # NOTE: manual reassignment of cluster 1949 to the group of 1958 (not in the saved cross.class.cor.df.rda, where 1949 is in group 761)

cl.df$cl = as.character(cl.df$cl)
cross.class.cor.df = as.data.frame(as.table(cl.tf.cor[cl.glut, cl.gaba]))
colnames(cross.class.cor.df)=c("glut.cl","gaba.cl","cor")
cross.class.cor.df = cross.class.cor.df %>% left_join(cl.df[,c("cl","subclass_id_label")],by=c("glut.cl"="cl")) %>% left_join(cl.df[,c("cl","subclass_id_label")],by=c("gaba.cl"="cl"))
cross.class.cor.df = cross.class.cor.df %>% arrange(-cor)
save(cross.class.cor.df, cl.group,file="cross.class.cor.df.rda")

