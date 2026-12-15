# plot_merfish.R
# Extended Data Fig. 19: MERFISH sections of four glutamatergic-GABAergic cluster pairs (top) and
#   imputed expression of their shared TF (Nkx2-4, Tbx3, Hmx2) in glutamatergic and GABAergic cells.
# Run after gaba_glut_analysis.R and UMAP_constellation.R (uses merfish.anno, cl.color, cl.gaba, cl.glut,
#   cl.group, select.cl.center.df, select.gaba.cl, select.glut.cl). Needs merfish.impute.dat.rda (imputed
#   MERFISH expression, ABC-WMB atlas) and scrattch.bigcat (get_cols_fbm).
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R + Python) accompanying
# Kim et al., "Molecular and functional organization of hypothalamus and
# amygdala neuron types". Written by a co-author.
# The glutamatergic-GABAergic similarity is computed at the whole-brain level; the figures
# highlight the HY-EA part.
gaba.glut.sections= c("1199651066","1199651042","1199651036", "1199651005","1199650975")

# top.cross.class.cor.df: now made in UMAP_constellation.R (it was needed there first)
# select.group = cl.group %>% filter(cl %in% select.cl) %>% arrange(group)   # (overwritten below)

cl.group[cl.group$cl==740,"group"]=738   # NOTE: manual reassignment of cluster 740 to group 738
select.cl = select.cl.center.df %>% pull(cl)

select.group = c(776,738,758,784)   # NOTE: Louvain group numbers of the saved cl.group (cross.class.cor.df.rda); a new Louvain run may renumber them
select.cl.group = cl.group %>% filter(group %in% select.group & cl %in% select.cl)
select.cl.grop = select.cl.group %>% filter(cl != 2034)   # NOTE: typo ("grop"), so cluster 2034 is NOT removed from select.cl.group below (2034 is in group 776)

g.sections = list("738"=c("1199651042","1199651036"), "784"=c("1199651042","1199651036"), "758"=c("1199651069","1199651066"),"776"=c("1199651042","1199651039"))
all.sections= unique(unlist(g.sections))
tmp.anno = merfish.anno %>% filter(CCF_bin_y >1 & abs(CCF_bin_x) < 2 & section %in% all.sections)
for(g in select.group){
  tmp.cl = select.cl.group %>% filter(group==g) %>% pull(cl)
  select.glut = intersect(tmp.cl, select.glut.cl)
  select.gaba = intersect(tmp.cl, select.gaba.cl)
  select.cells = tmp.anno %>% filter(cl %in% c(select.gaba, select.glut) & avg.cor > 0.5) %>% pull(cell_id)
  select.sections=g.sections[[as.character(g)]]
  pdf(paste0(g,".cross.class.top.pairs.new.pdf"),height=4,width=10)
  plot_sections(tmp.anno, meta.f="cluster_id_label",coord.to.use="CCF_bin",meta.col=cl.color, select.cells= select.cells, sections=select.sections,show.legend="none", label.center=T, label.repel=TRUE,raster=TRUE,label.cex=3, fg.cex=0.6, bg.color="gray")
  dev.off()
}

indir <- fpath_WB   # NOTE: AIT21 whole-mouse-brain folder with merfish.impute.dat.rda
tmp=load(file.path(indir, "merfish.impute.dat.rda"))

g.genes = list("738"="Nkx2-4", "784"="Tbx3", "758"="Hmx2","776"="Hmx2")
select.genes=unique(unlist(g.genes))
gene.dat = get_cols_fbm(merfish.impute.dat, cols=tmp.anno$cell_id, rows=select.genes)
save(gene.dat, file="gene.dat.rda")

for(g in select.group){
  print(g)
  gene = g.genes[[as.character(g)]]
  print(gene)
  exp = gene.dat[gene, tmp.anno$cell_id]
  exp[exp > 5]= 5
  tmp.anno$gene.exp.bin = cut(exp, 100)  
  select.sections=g.sections[[as.character(g)]]
  print(select.sections)
  meta.col = setNames(colorRampPalette(c("gray","orange3","red"))(100), levels(tmp.anno$gene.exp.bin))
  select.cells = tmp.anno %>% filter(cl %in% cl.glut) %>% pull(cell_id)
  pdf(paste0(g,".", gene, ".glut.pdf"),height=4,width=10)
  plot_sections(tmp.anno, meta.f="gene.exp.bin", coord.to.use="CCF_bin",select.cells=select.cells, meta.col=meta.col, sections=select.sections, fg.alpha=0.7, fg.cex=0.3, bg.cex=0.03, bg.alpha=0.1, ncol=2,raster=TRUE)
  dev.off()

  select.cells = tmp.anno %>% filter(cl %in% cl.gaba) %>% pull(cell_id)
  select.anno = tmp.anno %>% filter(cell_id %in% select.cells)
  pdf(paste0(g,".", gene, ".gaba.pdf"),height=4,width=10)
  plot_sections(tmp.anno, meta.f="gene.exp.bin", coord.to.use="CCF_bin",select.cells=select.cells, meta.col=meta.col, sections=select.sections, fg.alpha=0.7, fg.cex=0.3, bg.cex=0.03, bg.alpha=0.1, ncol=2,raster=TRUE)
  dev.off()
}






