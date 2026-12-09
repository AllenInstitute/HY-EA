# HY_EA_Rev_Fig_2_S1-3_UMAPs.R
# Figure 1a (UMAP), Figure 2b-g and Extended Data Figs 1b-d, 2b-d and 3b-d: UMAPs and constellation plots.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

setwd(paste0(fpath_out,"/Fig_2/umap_constellation"))
outpath = d = getwd()

source("path/to/umap.R")
source("path/to/reduceDimension_plot.R")
source("path/to/plot_constellation.R")

#Load ABC atlas info
load("path/to/select.markers.rda")
load('path/to/impute.dat.list.rda')
load('path/to/cl.bin.rda')
load('path/to/rm.eigen.rda')

impute.dat.big = impute.dat.list[[1]]
ds = open_dataset("path/to/comb_de_parquet/")

###############
# HY-EA groups
###############
load("path/to/HY_EA.ref.meta.rda")
HY_EA.ref.meta <- anno.df.all %>% filter(class_id %in% select.class.HY_EA)
HY_EA.ref.meta$cl <- as.factor(HY_EA.ref.meta$cl)

# 1.	HY-EA (whole) 
# •	<PROJECT_ROOT>/Data/HY-EA.ref_AIT21.rda
# 2.	HY-EA (GABA-1) 
# •	Please take a subset of HY-EA.ref_AIT21.rda whose class id is 11 (CNU-HYa GABA)
# 3.	HY-EA (GABA-2)
# •	Please take a subset of HY-EA.ref_AIT21.rda whose class id is 12 (HY GABA)
# 4.	HY-EA (Glut) 
# •	Please take a subset of HY-EA.ref_AIT21.rda whose class ids are 13-16 (CNU-HYa Glut, HY Glut, HY Gnrh1 Glut, HY MM Glut)

cl.group <- list()
cl.group[["HY-EA"]] <- droplevels(unique(HY_EA.ref.meta$cl))
cl.group[["HY-EA_GABA1"]] <- droplevels(unique(HY_EA.ref.meta$cl[HY_EA.ref.meta$ class_id == 11]))
cl.group[["HY-EA_GABA2"]] <- droplevels(unique(HY_EA.ref.meta$cl[HY_EA.ref.meta$ class_id == 12]))
cl.group[["HY-EA_Glut"]] <- droplevels(unique(HY_EA.ref.meta$cl[HY_EA.ref.meta$ class_id %in% c(13:16)]))

# save(cl.group, file=file.path(d, "cl.group.rda"))


###############
# UMAP loop
###############

anno.df = HY_EA.ref.meta
rownames(anno.df) = anno.df$sample_id

# cluster
cluster_id = setNames(anno.df$cluster_id, anno.df$sample_id)
cl.color = setNames(clus.df$cluster_color, clus.df$cluster_id)
# supertype
cl.st <- setNames(anno.df$supertype_id, anno.df$sample_id)
st.color <- setNames(sup.df$supertype_color, sup.df$supertype_id)
# subclass 
# cl.subclass = setNames(anno.df$subclass_label, anno.df$sample_id)
cl.subclass = setNames(anno.df$subclass_id, anno.df$sample_id)
# sc.color <- setNames(sclass.df$subclass_color, sclass.df$subclass_id_label) #!!!!!
sc.color <- setNames(sclass.df$subclass_color, sclass.df$subclass_id) #!!!!!
sc.label <- setNames(sclass.df$subclass_id_label, sclass.df$subclass_id_label)
# class 
class.cl <- setNames(anno.df$class_id_label, anno.df$sample_id)
c.color <- setNames(class.df$class_color, class.df$class_id_label)
class.label  <- setNames(class.df$class_id_label, class.df$class_id_label)
# region
reg.cl = setNames(anno.df$region_label, anno.df$sample_id)
sub.col = unique(broad_region[,c("region_label","region_color2")]) #!!!!!
region.col = setNames(sub.col[[2]], sub.col[[1]])
# broad region
# breg.cl = setNames(anno.df$broad_region, anno.df$sample_id)
# sub.col = unique(broad_region[,c("broad_region","broad_region_color")])
# bregion.col = setNames(sub.col[[2]], sub.col[[1]])
# nt types
nt.cl = setNames(anno.df$nt_type_label, anno.df$sample_id)
nt.col = setNames(nt_types$nt_type_color, nt_types$nt_type_label)


### HEAD subclass colors
# prefix = "HEAD"
# umap.fn = file.path(d,paste0(prefix, ".umap.2d.csv"))
# umap.df = as.data.frame(fread(umap.fn,header=TRUE))
# row.names(umap.df) = umap.df[[1]] 
# umap.df = umap.df[,-1]
# 
# select.cells <- names(cl[cl %in% cl.group[[prefix]]])
# umap.df <- umap.df[rownames(umap.df) %in% select.cells,]
# 
# head.anno <- anno.df[rownames(umap.df),]
# 
# subclass.cols <- setNames(sample(scrattch.io::varibow(length(unique(head.anno$subclass_id)))),unique(head.anno$subclass_id) )
# sclass.df$HEAD.col <- subclass.cols[match(sclass.df$subclass_id,names(subclass.cols))]
# 
# sclass.df %>% write_sheet(ssr, sheet="Level2")

###############
# UMAP loop
###############

load("path/to/cl.group.rda")

#cl should be char not int
cl = setNames(HY_EA.ref.meta$cl, HY_EA.ref.meta$sample_id)

for(prefix in names(cl.group)){
  find_group_umap(cl.group[[prefix]], d, prefix)
  #  plot_umap(prefix,d, cex=0.3, alpha=0.7)
}

select.cl = cl.group[[prefix]]
cl.sample.size=500


###############
# plot some umaps
###############

library(gridExtra)

#clus.df$cl <- as.character(as.integer(clus.df$cl))
cl.df$cluster_size <- cl.df$v2.size + cl.df$v3.size + cl.df$multiome.size
cl.df$cluster_color <- clus.df$cluster_color[match(cl.df$cluster_id, clus.df$cluster_id)]

for(prefix in names(cl.group)){
  #prefix=names(cl.group)[1]
  print(prefix)
  
  cex=0.05 
  alpha=0.5
  dpi = 300
  
  umap.fn = file.path("path/to/",prefix, ".umap.2d.csv")
  umap.df = as.data.frame(fread(umap.fn,header=TRUE))
  row.names(umap.df) = umap.df[[1]] 
  umap.df = umap.df[,-1]
  
  select.cells <- names(cl[cl %in% cl.group[[prefix]]])
  umap.df <- umap.df[rownames(umap.df) %in% select.cells,]
  
  tmp.cl <- cl[names(cl) %in% rownames(umap.df)]
  
  
  outpath= file.path(d,prefix)
  
  
  if (!file.exists(outpath)) {
    dir.create(outpath)
  }
  
  #=========
  print("cluster")
  g= plot_RD_cl(umap.df, cl=cluster_id[row.names(umap.df)],cl.color = cl.color, alpha=alpha, cex=cex,fn.size=3,label.center=TRUE, no.shape=TRUE,
                raster=T, dpi=dpi)  
  ggsave(g, file=file.path(outpath, paste0(prefix, ".cl.pdf")),height=10,width=10)
  
  plot.new()
  png(file.path(outpath, paste0(prefix, ".cl.png")),height=800,width=800)
  print({
    plot_RD_cl(umap.df, cl=cluster_id[row.names(umap.df)],
               cl.color = cl.color, alpha=alpha, 
               cex=cex,fn.size=3,
               label.center=F, no.shape=TRUE,
               raster=T, dpi=dpi) 
  }) 
  dev.off()
  
  #=========
  print("supertype")
  g= plot_RD_cl(umap.df, cl=cl.st[row.names(umap.df)],cl.color=st.color, alpha=alpha, cex=cex,fn.size=3,label.center=TRUE, no.shape=TRUE,
                raster=T, dpi=dpi)  
  ggsave(g, file=file.path(outpath, paste0(prefix, ".supertype.pdf")),height=10,width=10)
  
  png(file.path(outpath, paste0(prefix, ".supertype.png")),height=800,width=800)
  print({
    plot_RD_cl(umap.df, cl=cl.st[row.names(umap.df)],cl.color=st.color, alpha=alpha, cex=cex,fn.size=3,label.center=F, no.shape=TRUE,
               raster=T, dpi=dpi)  
  }) 
  dev.off()
  
  #=========
  print("subclass == Level2")
  g= plot_RD_cl(umap.df, cl=cl.subclass[row.names(umap.df)],cl.color=sc.color, alpha=alpha, cex=cex,fn.size=3,label.center=TRUE, no.shape=TRUE,
                raster=T, dpi=dpi)  
  ggsave(g, file=file.path(outpath, paste0(prefix, ".subclass.pdf")),height=10,width=10)
  
  png(file.path(outpath, paste0(prefix, ".subclass.png")),height=800,width=800)
  print({
    plot_RD_cl(umap.df, cl=cl.subclass[row.names(umap.df)],cl.color=sc.color, alpha=alpha, cex=cex,fn.size=3,label.center=F, no.shape=TRUE,
               raster=T, dpi=dpi)  
  }) 
  dev.off()
  
  #=========
  print("class == class")
  g= plot_RD_cl(umap.df, cl=class.cl[row.names(umap.df)],cl.color=c.color, alpha=alpha, cex=cex,fn.size=3,label.center=TRUE, no.shape=TRUE, raster=T, dpi=dpi)  
  ggsave(g, file=file.path(outpath, paste0(prefix, ".class.pdf")),height=10,width=10)
  
  png(file.path(outpath, paste0(prefix, ".class.png")),height=800,width=800)
  print({
    plot_RD_cl(umap.df, cl=class.cl[row.names(umap.df)],cl.color=c.color, alpha=alpha, cex=cex,fn.size=3,label.center=F, no.shape=TRUE, raster=T, dpi=dpi)  
  }) 
  dev.off()
  
  #=========
  print("region")
  region.col["PAL"] = "#008000"
  g= plot_RD_meta(umap.df, 
                  meta=factor(reg.cl[row.names(umap.df)]), 
                  meta.col=region.col[names(region.col) %in% levels(factor(anno.df[row.names(umap.df),"region_label"]))], 
                  show.legend=TRUE,
                  alpha=alpha, cex=cex,raster=T, dpi=dpi) 
  
  leg <- cowplot::get_legend(g)
  # cowplot::save_plot(file=file.path(outpath, paste0(prefix, ".region.legend.pdf")), leg)
  ggsave(file=file.path(outpath, paste0(prefix, ".region.legend_adj.pdf")),
         grid.arrange(grobs=list(leg),nrow = 1, ncol=1), height=10,width=10)
  g = g + theme_void() + theme(legend.position = "none")
  ggsave(g, file=file.path(outpath, paste0(prefix, ".region_adj.pdf")),height=10,width=10)
  
  png(file.path(outpath, paste0(prefix, ".region_adj.png")),height=800,width=800)
  print({
    g
  }) 
  dev.off()
  
  
  # #=========
  # print("broad region")
  # g= plot_RD_meta(umap.df, 
  #                 meta=factor(breg.cl[row.names(umap.df)]), 
  #                 meta.col=bregion.col[names(bregion.col) %in% levels(factor(anno.df[row.names(umap.df),"broad_region"]))],
  #                 alpha=alpha, cex=cex,legend.size=2, raster=T, dpi=dpi) 
  # leg <- cowplot::get_legend(g)
  # ggsave(file=file.path(outpath, paste0(prefix, ".broadregion.legend.pdf")),
  #        marrangeGrob(list(leg),nrow = 1, ncol=1), height=10,width=10)
  # g = g + theme_void() + theme(legend.position = "none")
  # ggsave(g, file=file.path(outpath, paste0(prefix, ".broadregion.pdf")),height=10,width=10)
  # 
  # png(file.path(outpath, paste0(prefix, ".broadregion.png")),height=800,width=800)
  # print({
  #   g
  # }) 
  # dev.off()
  
  
  #=========
  print("nt_types")
  nt.col["Glut-GABA"] = "#702963"; nt.col["Hist"] = "#A34C00"
  g= plot_RD_meta(umap.df, meta=factor(nt.cl[row.names(umap.df)]), 
                  meta.col=nt.col[names(nt.col) %in% levels(factor(anno.df[row.names(umap.df),"nt_type_label"]))],
                  alpha=alpha, cex=cex,legend.size=2, raster=T, dpi=dpi) 
  leg <- cowplot::get_legend(g)
  ggsave(file=file.path(outpath, paste0(prefix, ".nt.legend_adj.pdf")), marrangeGrob(list(leg),nrow = 1, ncol=1), height=10,width=10)
  g = g + theme_void() #+ theme(legend.position = "none")
  ggsave(g, file=file.path(outpath, paste0(prefix, ".nt_type_adj.pdf")),height=10,width=10)
  
  png(file.path(outpath, paste0(prefix, ".nt_types_adj.png")),height=800,width=800)
  print({
    g
  }) 
  dev.off()
  
  
}



###############################
# constellation GLOBAL
###############################


### supertype constellation for global dataset
st.cl = with(anno.df %>% filter(platform=="10X_cells_v3" & !is.na(subclass_label)), setNames(supertype_id, sample_id))

rd.dat.df = read_parquet("HY-EA.rd.parquet")
rd.dat = as.matrix(rd.dat.df[,-1])
row.names(rd.dat) = rd.dat.df[[1]]
rd.dat = rd.dat[intersect(rownames(rd.dat),names(st.cl)),]


result = get_knn_graph(rd.dat, cl=st.cl, k =50)
save(result, file="supertype.knn.graph.result.rda")

load("supertype.knn.graph.result.rda")
knn.cl.df = result$knn.cl.df
knn.cl.df = knn.cl.df %>% group_by(cl.from) %>% mutate(cl.from.rank = rank(-Freq))
knn.cl.df = knn.cl.df %>% group_by(cl.to) %>% mutate(cl.to.rank = rank(-Freq))
select.knn.cl.df = with(knn.cl.df, knn.cl.df[ (frac > 0.03 | frac > 0.003 & Freq > 25) &  (cl.from.rank < 4| cl.to.rank < 4),])

select.knn.cl.df = with(knn.cl.df, knn.cl.df[ (frac > 0.03 | frac > 0.005 & Freq > 250) &  (cl.from.rank < 4| cl.to.rank < 4),])

super.df <- anno.df %>% 
  group_by(supertype_id, supertype_label) %>% 
  summarise(size=n()) 
super.df$supertype_color <- sup.df$supertype_color[match(super.df$supertype_id,sup.df$supertype_id)]
super.df$subclass_id <- cl.df$subclass_id[match(super.df$supertype_id, cl.df$supertype_id)]
super.df$subclass_color <- sclass.df$subclass_color[match(super.df$subclass_id, sclass.df$subclass_id)]  
super.df$class_id <- cl.df$class_id[match(super.df$supertype_id, cl.df$supertype_id)]
super.df$class_color <- class.df$class_color[match(super.df$class_id, class.df$class_id)]  



for(prefix in names(cl.group)[1]){
  
  print(prefix)
  outpath= file.path(getwd(),prefix)
  
  umap.fn = file.path(d,paste0(prefix, ".umap.2d.csv"))
  umap.df = as.data.frame(fread(umap.fn,header=TRUE))
  row.names(umap.df) = umap.df[[1]] 
  umap.df = umap.df[,-1]
  
  cl.center.df = as.data.frame(get_RD_cl_center(umap.df,st.cl))
  cl.center.df$cl = row.names(cl.center.df)
  cl.center.df$supertype_id <- cl.center.df$cl
  super.df$supertype_id <- as.character(as.integer(super.df$supertype_id))
  cl.center.df <- cl.center.df %>% left_join(super.df)
  colnames(cl.center.df)[colnames(cl.center.df) == "size"] <- "cluster_size" 
  cl.center.df$cluster_color <- cl.center.df$supertype_color 
  #cl.center.df$cluster_color <- cl.center.df$subclass_color
  #cl.center.df$cluster_color <- cl.center.df$class_color
  
  cl.center.df$cluster_id <- cl.center.df$supertype_id
  cl.center.df$cluster_label <- cl.center.df$supertype_label
  
  if(prefix == "HY-EA"){
    select.knn.cl.df = with(knn.cl.df, knn.cl.df[ (frac > 0.03 | frac > 0.005 & Freq > 150) &  (cl.from.rank < 4| cl.to.rank < 4),]) #Freq > 250
    
    sz = 30
    
  } else{
    select.knn.cl.df = with(knn.cl.df, knn.cl.df[ (frac > 0.03 | frac > 0.005 & Freq > 150) &  (cl.from.rank < 4| cl.to.rank < 4),])
    sz = 20
  }
  
  
  tmp.cl = cl.center.df$cl
  tmp.knn.cl.df = select.knn.cl.df  %>% filter(cl.from %in% tmp.cl & cl.to %in% tmp.cl)
  
  plot_constellation(knn.cl.df = tmp.knn.cl.df, 
                     cl.center.df = cl.center.df, 
                     out.dir = outpath,
                     prefix=paste0(prefix,".repel.supertype"),
                     node.dodge = TRUE,
                     exxageration = 3,
                     label_repel = TRUE,
                     label.size = 3,
                     return.list = F,
                     plot.height = sz,
                     plot.width = sz)
  
  
  
  cl.center.df$cluster_color <- cl.center.df$subclass_color
  
  plot_constellation(knn.cl.df = tmp.knn.cl.df, 
                     cl.center.df = cl.center.df, 
                     out.dir = outpath,
                     prefix=paste0(prefix,".repel.supertype.subclasscolor"),
                     node.dodge = TRUE,
                     exxageration = 3,
                     label_repel = TRUE,
                     label.size = 3,
                     return.list = F,
                     plot.height = sz,
                     plot.width = sz)
  
  # if(prefix == "HEAD"){
  #   cl.center.df$cluster_color <- cl.center.df$class_color
  #   
  #   plot_constellation(knn.cl.df = tmp.knn.cl.df, 
  #                      cl.center.df = cl.center.df, 
  #                      out.dir = outpath,
  #                      prefix=paste0(prefix,".repel.supertype.classcolor"),
  #                      node.dodge = TRUE,
  #                      exxageration = 3,
  #                      label_repel = TRUE,
  #                      label.size = 3,
  #                      return.list = F,
  #                      plot.height = sz,
  #                      plot.width = sz)
  # }
}




#library(Hmisc,lib.loc = file.path(PROJECT_ROOT, "mct-t200/Cindy_analysis/my_Tools/myPY/envs/r4_env/lib/R/library"))
#library(ggforce,lib.loc = file.path(PROJECT_ROOT, "mct-t200/Cindy_analysis/my_Tools/myPY/envs/r4_env/lib/R/library"))




###############################
# constellation GLOBAL
###############################

load("supertype.knn.graph.result.rda")
st.cl = with(anno.df %>% filter(platform=="10X_cells_v3" & !is.na(subclass_id_label)), setNames(supertype_id, sample_id))

knn.cl.df = result$knn.cl.df
knn.cl.df = knn.cl.df %>% group_by(cl.from) %>% mutate(cl.from.rank = rank(-Freq))
knn.cl.df = knn.cl.df %>% group_by(cl.to) %>% mutate(cl.to.rank = rank(-Freq))
select.knn.cl.df = with(knn.cl.df, knn.cl.df[ (frac > 0.03 | frac > 0.003 & Freq > 25) &  (cl.from.rank < 4| cl.to.rank < 4),])

select.knn.cl.df = with(knn.cl.df, knn.cl.df[ (frac > 0.03 | frac > 0.005 & Freq > 200) &  (cl.from.rank < 4| cl.to.rank < 4),])


for(prefix in names(cl.group)[2:4]){
  
  print(prefix)
  outpath= file.path(getwd(),prefix)
  
  umap.fn = file.path(d,paste0(prefix, ".umap.2d.csv"))
  umap.df = as.data.frame(fread(umap.fn,header=TRUE))
  row.names(umap.df) = umap.df[[1]] 
  umap.df = umap.df[,-1]
  
  super.df <- anno.df %>% 
    group_by(supertype_id, supertype_label) %>% 
    summarise(size=n()) 
  super.df$supertype_color <- sup.df$supertype_color[match(super.df$supertype_id,sup.df$supertype_id)]
  super.df$subclass_id <- cl.df$subclass_id[match(super.df$supertype_id, cl.df$supertype_id)]
  super.df$subclass_color <- sclass.df$subclass_color[match(super.df$subclass_id, sclass.df$subclass_id)]  
  super.df$class_id <- cl.df$class_id[match(super.df$supertype_id, cl.df$supertype_id)]
  super.df$class_color <- class.df$class_color[match(super.df$class_id, class.df$class_id)]  
  
  cl.center.df = as.data.frame(get_RD_cl_center(umap.df,st.cl))
  cl.center.df$cl = row.names(cl.center.df)
  cl.center.df$supertype_id <- cl.center.df$cl
  #super.df$supertype_id <- as.character(as.integer(super.df$supertype_id))
  cl.center.df <- cl.center.df %>% left_join(super.df)
  colnames(cl.center.df)[colnames(cl.center.df) == "size"] <- "cluster_size" 
  #cl.center.df$cluster_color <- cl.center.df$supertype_color 
  cl.center.df$cluster_color <- cl.center.df$subclass_color
  #cl.center.df$cluster_color <- cl.center.df$class_color
  
  cl.center.df$cluster_id <- cl.center.df$supertype_id
  cl.center.df$cluster_label <- cl.center.df$supertype_label
  
  
  tmp.cl = cl.center.df$cl
  tmp.knn.cl.df = select.knn.cl.df  %>% filter(cl.from %in% tmp.cl & cl.to %in% tmp.cl)
  
  
  #save(knn.cl.df, cl.center.df, file="HEAD.st.graph.rda")
  #load("HEAD.st.graph.rda")
  
  #library(Hmisc,lib.loc = file.path(PROJECT_ROOT, "mct-t200/Cindy_analysis/my_Tools/myPY/envs/r4_env/lib/R/library"))
  #library(ggforce,lib.loc = file.path(PROJECT_ROOT, "mct-t200/Cindy_analysis/my_Tools/myPY/envs/r4_env/lib/R/library"))
  
  
  
  plot_constellation(knn.cl.df = tmp.knn.cl.df, 
                     cl.center.df = cl.center.df, 
                     out.dir = outpath,
                     prefix=paste0(prefix,".repel.supertype.subclasscolor"),
                     node.dodge = TRUE,
                     exxageration = 3,
                     label_repel = TRUE,
                     label.size = 3,
                     return.list = F,
                     plot.height = 20,
                     plot.width = 20)
}


