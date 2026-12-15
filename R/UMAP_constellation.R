# UMAP_constellation.R
# Figure 5d-e: HY-EA UMAP coloured by max.cor, and constellation plot of the most similar
#   glutamatergic-GABAergic cluster pairs (Pearson r > 0.93 on TF markers and kNN fraction > 0.3).
# Run after gaba_glut_analysis.R (uses cl, cl.df, col.df, max.cor.col, cl.gaba, cl.glut, cl.group,
#   class.color, cl.color, cross.class.cor.df). Inputs from the Fig. 2 UMAP run (R/HY_EA_Rev_Fig_2_S1-3_UMAPs.R
#   with R/Source_file/umap.R): HY-EA.umap.2d.csv and HY-EA.rd.parquet (PCs of the HY-EA marker genes).
# Then run plot_merfish.R (ED Fig. 19), which uses select.cl.center.df, select.gaba.cl and select.glut.cl.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types". Written by a co-author.
# The glutamatergic-GABAergic similarity is computed at the whole-brain level; the figures
# highlight the HY-EA part.
#Load the relevant libraries.  
library(ggplot2)
library(scrattch.vis)
library(scrattch.hicat)
library(Matrix)
library(dplyr)
library(tidyr)
library(parallel)
library(bigstatsr)
library(scrattch.bigcat)
library(data.table)
library(arrow)
library(BiocNeighbors)


script.dir <- fpath_bigcat   # NOTE: was a colleague's script folder; GPL-3 helpers in third_party/scrattch.bigcat
source(file.path(script.dir,"reduceDimension_plot.R"))
source(file.path(script.dir,"plot_constellation.R"))

############
## load updated annos from gsheet
############
d = file.path(fpath_out, "Cindy/umap_constellation")   # NOTE: folder with HY-EA.umap.2d.csv and HY-EA.rd.parquet


###############
# plot some umaps
###############
cl.df$cluster_size <- cl.df$v2.size + cl.df$v3.size + cl.df$multiome.size
cl.df$cluster_color <- cl.color[cl.df$cluster_id_label]


prefix="HY-EA"
print(prefix)
cex=0.05 
alpha=0.5
dpi = 300
  
umap.fn = file.path(d,paste0(prefix, ".umap.2d.csv"))
umap.df = as.data.frame(fread(umap.fn,header=TRUE))
row.names(umap.df) = umap.df[[1]] 
umap.df = umap.df[,-1]
tmp.cl <- cl[names(cl) %in% rownames(umap.df)]
tmp.cl = tmp.cl[tmp.cl %in% col.df$cl]
meta = setNames(col.df[as.character(tmp.cl),"max.cor.bin"], names(tmp.cl))
outpath= "./"
g= plot_RD_meta(umap.df[names(tmp.cl),],meta=meta,meta.col = max.cor.col, alpha=alpha, cex=cex, raster=T, dpi=dpi,show.legend=FALSE)  
ggsave(g, file=file.path(outpath, paste0(prefix, ".max.cor.pdf")),height=10,width=10)

###############################
# constellation HY-EA
###############################

### cl constellation for global dataset
rd.dat.df = read_parquet(file.path(d,"HY-EA.rd.parquet"))
rd.dat = as.matrix(rd.dat.df[,-1])
row.names(rd.dat) = rd.dat.df[[1]]
rd.dat = rd.dat[intersect(rownames(rd.dat),names(tmp.cl)),]

gaba.cells = names(tmp.cl)[tmp.cl %in% cl.gaba]
glut.cells = names(tmp.cl)[tmp.cl %in% cl.glut]

k=15
method="Annoy.Cosine"   # NOTE: cosine kNN on the PCs in HY-EA.rd.parquet; no seed set
mc.cores=5

query.cells=gaba.cells
ref.cells= glut.cells
knn.result = get_knn_batch(rd.dat[query.cells,], rd.dat[ref.cells,], k, method = method, 
  batch.size = 10000, mc.cores = mc.cores, transposed = FALSE, 
  return.distance = TRUE)
knn = knn.result[[1]]
knn.dist = knn.result[[2]]
colnames(knn) = colnames(knn.dist) = 1:ncol(knn)
knn.dist = as.data.frame(as.table(knn.dist), stringsAsFactors = FALSE)
knn.id = as.data.frame(as.table(knn), stringsAsFactors = FALSE)
knn.df = cbind(knn.id, knn.dist[, 3])
colnames(knn.df) = c("sample_id", "k", "ref_id", "dist")
knn.df$cl = cl[knn.df$sample_id]
knn.df$knn.cl = cl[ref.cells[knn.df$ref_id]]
knn.df1=knn.df

query.cells=glut.cells
ref.cells= gaba.cells
knn.result = get_knn_batch(rd.dat[query.cells,], rd.dat[ref.cells,], k, method = method, 
  batch.size = 10000, mc.cores = mc.cores, transposed = FALSE, 
  return.distance = TRUE)
knn = knn.result[[1]]
knn.dist = knn.result[[2]]
colnames(knn) = colnames(knn.dist) = 1:ncol(knn)
knn.dist = as.data.frame(as.table(knn.dist), stringsAsFactors = FALSE)
knn.id = as.data.frame(as.table(knn), stringsAsFactors = FALSE)
knn.df = cbind(knn.id, knn.dist[, 3])
colnames(knn.df) = c("sample_id", "k", "ref_id", "dist")
knn.df$cl = cl[knn.df$sample_id]
knn.df$knn.cl = cl[ref.cells[knn.df$ref_id]]
knn.df2=knn.df
knn.df = rbind(knn.df1,knn.df2)

knn.cl.df = knn.df %>% group_by(cl, knn.cl) %>% dplyr::summarise(Freq = n())
colnames(knn.cl.df)[1:2] = c("cl.from", "cl.to")
from.size = knn.cl.df %>% group_by(cl.from) %>% dplyr::summarize(from.total = sum(Freq))
to.size = knn.cl.df %>% group_by(cl.to) %>% dplyr::summarize(to.total = sum(Freq))
total = sum(knn.cl.df$Freq)
knn.cl.df = knn.cl.df %>% left_join(from.size) %>% left_join(to.size)
knn.cl.df = knn.cl.df %>% mutate(odds = Freq/(from.total * 
                                   as.numeric(to.total)/total))
knn.cl.df = knn.cl.df %>% mutate(pval.log = phyper(q = Freq - 
                                   1, m = to.total, n = total - to.total, k = from.total, 
                                   lower.tail = FALSE, log.p = TRUE))
knn.cl.df$frac = knn.cl.df$Freq/knn.cl.df$from.total

knn.cl.df = knn.cl.df %>% group_by(cl.from) %>% mutate(cl.from.rank = rank(-Freq))
knn.cl.df = knn.cl.df %>% group_by(cl.to) %>% mutate(cl.to.rank = rank(-Freq))

cl.center.df = as.data.frame(get_RD_cl_center(umap.df,tmp.cl))
cl.center.df$cl = row.names(cl.center.df)
cl.df = cl.df %>% mutate(cluster_size=v3.size + v2.size + multiome.size)
cl.center.df = cl.center.df %>% left_join(cl.df[,c("cl","cluster_id","cluster_size","cluster_id_label","class_label")])
cl.center.df$cluster_color <- class.color[cl.center.df$class_label]
cl.center.df = cl.center.df %>% left_join(cl.group)
row.names(cl.center.df)=cl.center.df$cl

save(knn.cl.df, cl.center.df, file="gaba.glut.knn.cl.df.rda")

top.cross.class.cor.df = cross.class.cor.df %>% filter(cor >0.93)   # moved here from plot_merfish.R line 3, which ran it first
select.cl = intersect(c(top.cross.class.cor.df$glut.cl, top.cross.class.cor.df$gaba.cl), unique(tmp.cl))
select.group.size=table(cl.group %>% filter(cl %in% select.cl) %>%pull(group))
select.group = names(select.group.size)[select.group.size >= 2]
select.cl = cl.group %>% filter(group %in% select.group) %>% pull(cl)
select.cl = setdiff(select.cl, "1552")   # NOTE: manual exclusion of cluster 1552

select.gaba.cl = intersect(select.cl, cl.gaba)
select.glut.cl = intersect(select.cl, cl.glut)
knn.cl.df = knn.cl.df %>% mutate(pair = paste(pmin(cl.from, cl.to),pmax(cl.from, cl.to)))
top.cross.class.cor.df = top.cross.class.cor.df %>% mutate(pair = paste(pmin(glut.cl,gaba.cl),pmax(glut.cl, gaba.cl)))
select.pairs = intersect(knn.cl.df %>% filter(frac > 0.3) %>% pull(pair), top.cross.class.cor.df$pair)   # pairs with kNN fraction > 0.3 and r > 0.93
select.knn.cl.df = knn.cl.df %>% filter(pair %in% select.pairs)
select.knn.cl.df = select.knn.cl.df %>% left_join(top.cross.class.cor.df[,c("pair","cor")])
select.knn.cl.df = select.knn.cl.df %>% left_join(cl.df[,c("cl","cluster_id")],by=c("cl.to"="cl"))%>% left_join(cl.df[,c("cl","cluster_id")],by=c("cl.from"="cl"))
# label positions nudged by hand for readability (clusters 1909, 1884, 2280)
cl.center.df[cl.center.df$cluster_id==1909,"x"]=cl.center.df[cl.center.df$cluster_id==1909,"x"] + 0.2
cl.center.df[cl.center.df$cluster_id==1884,"x"]=cl.center.df[cl.center.df$cluster_id==1884,"x"] + 0.2
cl.center.df[cl.center.df$cluster_id==1909,"y"]=cl.center.df[cl.center.df$cluster_id==1909,"y"] - 0.1
cl.center.df[cl.center.df$cluster_id==1884,"y"]=cl.center.df[cl.center.df$cluster_id==1884,"y"] - 0.1
cl.center.df[cl.center.df$cluster_id==2280,"y"]=cl.center.df[cl.center.df$cluster_id==2280,"y"] - 0.2


select.cl.center.df = cl.center.df[cl.center.df$cl %in% c(select.knn.cl.df$cl.from, select.knn.cl.df$cl.to),]
plot_constellation(knn.cl.df = select.knn.cl.df, 
                   cl.center.df = select.cl.center.df, 
                   out.dir = outpath,
                   prefix=paste0(prefix,".repel.gaba.glut.cl"),
                   node.dodge = TRUE,
                   exxageration = 0.6,
                   label_repel = TRUE,
                   max_size=7,
                   label.size = 2,
                   return.list = F,
                   plot.height =12,
                   plot.width = 12)

  

