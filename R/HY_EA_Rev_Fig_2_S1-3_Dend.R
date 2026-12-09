# HY_EA_Rev_Fig_2_S1-3_Dend.R
# Figure 2a and Extended Data Figs 1a, 2a and 3a: supertype dendrograms with bar plots; marker-gene dot plots.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(matrixStats)
library(ggfun)
library(ggraph)
library(igraph)
library(ggrepel)
library(aplot)
library(ggnewscale)
library(ggforce)
library(BoardGames)
library(tidyr)
library(parallel)
library(bigstatsr)
library(BiocNeighbors)
library(sna)
options(stringsAsFactors = FALSE)

#==============================================================================
# Load the data & additional functions
load("path/to/comb.dat.rda")
load("path/to/cl.group.rda")

source("path/to/group_dot_plot_legend.R")
source("path/to/modified_add_group_xpos.R")
source("path/to/plot_constellation.R")
source("path/to/umap.R")
devtools::source_gist("https://gist.github.com/cvanvelt/e0e48336f01c49aa616aaab4abf997d8")

addSmallLegend <- function(myPlot, pointSize = 0.75, textSize = 6, spaceLegend = 0.5, ncol=1) {
  myPlot +
    guides(shape = guide_legend(override.aes = list(size = pointSize)),
           color = guide_legend(override.aes = list(size = pointSize)),
           fill=guide_legend(ncol=ncol)) +
    theme(legend.title = element_text(size = textSize), 
          legend.text  = element_text(size = textSize),
          legend.key.size = unit(spaceLegend, "lines"))
}

########################################################################################
# Plot dendrogram 
ind_prefix = 2
prefix = names(cl.group)[ind_prefix] # "HY-EA"  "HY-EA_GABA1" "HY-EA_GABA2" "HY-EA_Glut" 
prefix

setwd(paste0(fpath_out,"/Fig_2/Dend_markers/"))
outpath = file.path(getwd(),prefix)

if(!file.exists(outpath)){
  dir.create(outpath)
} else{
  print("outpath exists")
}

#==================
# hierarchical dend

sub.cl.df <- cl.df[cl.df$cl %in% cl.group[[prefix]],]

hierDF <- as.hierDF(sub.cl.df, levels = c("class_id_label", "subclass_id_label","supertype_id_label"),rootname="wmb")
# Create a graph object
graph <- igraph::graph_from_data_frame( hierDF)

dummy <- ggraph::ggraph(graph, layout = 'dendrogram', circular = FALSE) + 
  ggraph::geom_edge_diagonal()

dend_leaves <- dummy[["data"]] %>% filter(leaf == TRUE)

n_leaves <- nrow(dend_leaves)

dend_leaves <- dend_leaves %>% left_join(sup.df[,c("supertype_id_label", "supertype_color","supertype_id")], by=c("name"="supertype_id_label"))

subclass.df <- dummy[["data"]] %>% filter(name %in% sclass.df$subclass_id_label) %>% left_join(sclass.df[,c("subclass_id_label","subclass_id", "subclass_color")], by=c("name"="subclass_id_label"))
subclass.df$subclass_id <- gsub( " .*$", "", subclass.df$name) 

class.nodes <-  dummy[["data"]] %>% filter(name %in% class.df$class_id_label) %>% left_join(class.df[,c("class_id_label", "class_color")], by=c("name"="class_id_label"))

#==================
# plot dend

flat_plot = ggraph::ggraph(graph, layout = 'dendrogram', circular = FALSE) + 
  ggraph::geom_edge_diagonal(width = 0.25,
                             color="grey50") +
  #supertype
  geom_point(data = dend_leaves, 
             aes(x=x, y=y, color=supertype_color),
             cex=0.4,
             shape=19) +
  # for ind_prefix > 1
  geom_text(data=dend_leaves,
            aes(x=x, y=y, label= supertype_id),
            size=2,hjust=1.3, vjust=0.5,
            angle=90)+ #,             direction='y')+
  scale_color_identity(guide = "none") +
  # subclass
  new_scale_color() +
  geom_point(data=subclass.df, 
             aes(x=x, y=y, color= subclass_color),
             cex=1,
             shape=19)+
  # geom_text(data=subclass.df, 
  #           aes(x=x, y=y,label = subclass_id), #label= name),
  #           size=2,hjust=1, vjust=0.5,
  #           angle=0)+ #,             direction='y')+
  geom_text(data=subclass.df,
            aes(x=x, y=y, label= subclass_id),
            size=2,hjust=-0.3, vjust=0.5,
            angle=90)+ #,             direction='y')+
  scale_color_identity(guide = "none") +
  # class
  new_scale_color() +
  geom_point(data=class.nodes, 
             aes(x=x, y=y, color= class_color),
             cex=1,
             shape=19)+
  geom_text_repel(data=class.nodes, 
                  aes(x=x, y=y, label= name),
                  size=2,hjust=1, vjust=0.5,
                  direction='y')+
  scale_color_identity(guide = "none") +
  scale_x_continuous(limits = c(-1,n_leaves + 1),
                     expand=c(0,0)) +  
  theme_void()  

# flat_plot

## subclass
plot.df <- cl.df[,c(4:12,26)] %>% group_by(supertype_label, supertype_id, supertype_id_label, subclass_id, subclass_label,subclass_id_label) %>% summarise(nr_clus = n())
plot.df <- dend_leaves %>% left_join(plot.df)#, by=c("name"="supertype_id_label"))

plot.df$subclass_id_label <- factor(plot.df$subclass_id_label, levels=sclass.df$subclass_id_label)
cols <- setNames(unique(sclass.df$subclass_color), unique(sclass.df$subclass_id_label))
n_leaves = nrow(dend_leaves)

l2plot <- ggplot(data=plot.df ) + 
  geom_tile(aes(x=x, y=1, fill=subclass_id_label)) +
  scale_size(range = c(0.5, 1)) +
  scale_fill_manual(values=cols, name = "Sublass", limits = force) +
  scale_x_continuous(limits = c(-1,n_leaves + 1),
                     expand=c(0,0)) +    theme_void()  +
  ylab("Subclass") + 
  theme(axis.title.y = element_text(size=8, hjust=1, vjust=0.5))
l2plot <- addSmallLegend(l2plot,pointSize = 0.5, textSize = 5, spaceLegend = 0.35, ncol=1)


## nt type
plot.df$nt_type_label <- sc.df.v9$nt_type_label[match(plot.df$subclass_id, sc.df.v9$subclass_id)]
plot.df$nt_type_label <- factor(plot.df$nt_type_label, levels=nt_types$nt_type_label)

cols <- setNames(unique(nt_types$nt_type_color), unique(nt_types$nt_type_label))
ntplot <- ggplot(data=plot.df) + 
  geom_tile(aes(x=x, y=1, fill=nt_type_label)) +
  scale_size(range = c(0.5, 1)) +
  scale_fill_manual(values=cols, name = "NT type", limits = force) +
  scale_x_continuous(limits = c(-1,n_leaves + 1),
                     expand=c(0,0)) +    theme_void() +
  ylab("NT type") + 
  theme(axis.title.y = element_text(size=8, hjust=1, vjust=0.5))
ntplot <- addSmallLegend(ntplot,pointSize = 0.5, textSize = 5, spaceLegend = 0.35, ncol=1)

## supertype
plot.df$supertype_id_label <- droplevels(factor(plot.df$supertype_id_label, levels=sup.df$supertype_id_label))
cols <- setNames(unique(sup.df$supertype_color), unique(sup.df$supertype_id_label))
stplot <- ggplot(data=plot.df ) + 
  geom_tile(aes(x=x, y=1, fill=supertype_id_label)) +
  scale_size(range = c(0.5, 1)) +
  scale_fill_manual(values=cols, name = "Supertype", limits = force) +
  scale_x_continuous(limits = c(-1,n_leaves + 1),
                     expand=c(0,0)) +    
  theme_void()
stplot <- addSmallLegend(stplot,pointSize = 0.5, textSize = 5, spaceLegend = 0.35, ncol=1)

## region plotting
anno <- anno.df.all %>% filter(cl %in% cl.group[[prefix]])

anno <- anno %>% left_join(dend_leaves[,c(1,2,4)], by=c("supertype_id_label"="name"))

anno$region_id <- broad_region$region_id[match(anno$region_label, broad_region$region_label)]
anno$region_color <- broad_region$region_color[match(anno$region_label, broad_region$region_label)]
anno$fig1_region <- broad_region$fig1_region_label[match(anno$region_label, broad_region$region_label)]
anno$summ_region <- broad_region$Summ_region[match(anno$region_label, broad_region$region_label)]

st.size <- cl.df %>% group_by(supertype_id) %>% 
  summarise(size = sum(multiome.size, v2.size, v3.size)) %>% 
  mutate(size=scales::label_comma()(size))
#mutate(size=scales::label_comma()(st.size$size))
dend_leaves <- dend_leaves %>% left_join(st.size)#, by=c("name"="supertype_id_label"))

panel_width =0.2
offset = 0
bar_variables = "region"

# region rectangles
rect <- anno %>%
  select(supertype_id,x, supertype_label, region_label, region_color, region_id) %>%        
  group_by(supertype_id,x, supertype_label, region_label, region_color, region_id) %>%
  # number of cells per Level2 per region
  mutate(ly_n = n()) %>%
  ungroup() %>%
  group_by(supertype_id,x) %>%
  arrange(region_id) %>%
  # number of cells per supertype
  mutate(supertype_n = n(),
         ly_frac = ly_n/supertype_n) %>%
  unique() %>%
  arrange(region_id) %>%
  mutate(ly_cum_frac = cumsum(ly_frac)) %>%
  ungroup() %>%
  arrange(x, supertype_id, region_id) %>%
  group_by(supertype_id,x) %>%
  mutate(xmin = x - 0.5,
         xmax = x + 0.5,
         ymax = -offset - lag(ly_cum_frac, default = 0)* panel_width,
         ymin = -offset - ly_cum_frac * panel_width)

rect$region_label <- droplevels(factor(rect$region_label, levels = broad_region$region_label))
cols <- setNames(unique(rect$region_color), unique(rect$region_label))

region <- ggplot() + geom_rect(data = rect,
                               aes(xmin = xmin,
                                   xmax = xmax,
                                   ymin = ymin,
                                   ymax = ymax,
                                   fill = region_label)) + 
  scale_fill_manual(values = cols, name="Region", limits = force) +
  scale_color_identity() +
  scale_x_continuous(limits = c(-1,n_leaves + 1), expand=c(0,0)) +
  # scale_x_continuous(limits = c(-1,n_leaves + 1), expand=c(0,0),
  #                    breaks = dend_leaves$x, labels=dend_leaves$size) +
  scale_y_continuous(breaks=c(min(rect$ymin), max(rect$ymax)), 
                     labels=c("0%", "100%")) +
  ylab("Region") + 
  theme_void() +  
  coord_cartesian(clip="off") +
  # theme(axis.text.x = element_text(angle = 90, hjust=1, vjust=0.5, size=8),
  #       axis.text.y = element_text(size=8, hjust=1, vjust=0.5),
  #       axis.title.y = element_text(size=8, hjust=1, vjust=0.5))
  theme(axis.text.y = element_text(size=6, hjust=1, vjust=0.5),
        axis.title.y = element_text(size=8, hjust=1, vjust=0.5))

region <- addSmallLegend(region, pointSize = 0.5, textSize = 5, spaceLegend = 0.35, ncol=1)

#################
### num of cells per supertypes
n_cell <- cl.df %>% 
  group_by(supertype_id,subclass_label) %>% 
  summarise(n = sum(v2.size, v3.size)) %>%
  ungroup() %>%
  mutate(adj_n = log10(n)) %>%
  mutate(f = adj_n/3) 

n_cell <- n_cell %>% 
  filter(supertype_id %in% st.df.HY_EA$supertype_id) %>% 
  left_join(dend_leaves[,c("x","y","supertype_id","name")])

n_cell$subclass_color <- sclass.df$subclass_color[match(n_cell$subclass_label, sclass.df$subclass_label)]

n_guides <- data.frame(y = c(100,1000,10000),
                       x = 0.5,
                       xend = n_leaves + 1,
                       label = c(100,1000,10000)) %>% mutate(yend = y)
ncell_plot <-   ggplot() + 
  geom_bar(data = n_cell,
           aes(x=x, 
               y=n+1,
               fill=subclass_color),stat = "identity") +
  # geom_text(data = n_guides,
  #           aes(x = 0,
  #               y = y,
  #               label = label),
  #           angle = 90, vjust = 0.5, hjust=1,
  #           size = 1.5) +
  geom_segment(data = n_guides,
               aes(x=x,
                   xend = xend,
                   y=y,
                   yend = yend),
               color="grey50",
               linetype="dashed",
               linewidth=0.25) +
  scale_fill_identity() +
  # scale_y_continuous(trans= trans_reverser('log10')) +
  scale_y_continuous(trans= trans_reverser('log10'),
                     breaks=c(100,1000,10000), 
                     labels=c("100","1000","10000")) +
  ylab("scRNA-seq cells\nper supertype") + 
  theme_void() + 
  # for HY-EA
  # scale_x_continuous(limits = c(-1,n_leaves + 1), expand=c(0,0)) +
  # theme(axis.text.y = element_text(size=6, hjust=1, vjust=0.5),
  #       axis.title.y = element_text(size=8, hjust=1, vjust=0.5))
  scale_x_continuous(limits = c(-1,n_leaves + 1), expand=c(0,0),
                     breaks = n_cell$x, labels=n_cell$supertype_id) +
  theme(axis.text.x = element_text(angle = 90, hjust=1, vjust=0.5, size=4),
        axis.text.y = element_text(size=6, hjust=1, vjust=0.5),
        axis.title.y = element_text(size=8, hjust=1, vjust=0.5))

#################
### num of merfish cells per supertypes (for HY-EA)
merfish.anno.ccf$supertype_id <- sup.df$supertype_id[match(merfish.anno.ccf$CDM_supertype_name, sup.df$supertype_id_label)]

n_mercell <- merfish.anno.ccf %>%
  filter(supertype_id %in% dend_leaves$supertype_id) %>%
  group_by(supertype_id) %>%
  summarise(n = n()) %>%
  ungroup() %>%
  mutate(adj_n = log10(n)) %>%
  mutate(f = adj_n/3) %>%
  left_join(dend_leaves[,c("x","y","supertype_id","name")]) %>%
  left_join(st.df.v9[,c("supertype_id","subclass_label")])

n_mercell$subclass_color <- sclass.df$subclass_color[match(n_mercell$subclass_label, sclass.df$subclass_label)]

n_guides <- data.frame(y = c(100,1000,10000),
                       x = 0.5,
                       xend = n_leaves + 1,
                       label = c(100,1000,10000)) %>% mutate(yend = y)

mercell_plot <-   ggplot() + 
  geom_bar(data = n_mercell,
           aes(x=x, 
               y=n+1,
               fill=subclass_color),stat = "identity") +
  # geom_text(data = n_guides,
  #           aes(x = 0,
  #               y = y,
  #               label = label),
  #           angle = 90, vjust = 0.5, hjust=1,
  #           size = 1.5) +
  geom_segment(data = n_guides,
               aes(x=x,
                   xend = xend,
                   y=y,
                   yend = yend),
               color="grey50",
               linetype="dashed",
               linewidth=0.25) +
  scale_fill_identity() +
  # scale_y_continuous(trans= trans_reverser('log10')) +
  scale_y_continuous(trans= trans_reverser('log10'),
                     breaks=c(100,1000,10000), 
                     labels=c("100","1000","10000")) +
  ylab("MERFISH cells\nper supertype") + 
  scale_x_continuous(limits = c(-1,n_leaves + 1), expand=c(0,0),
                     # breaks = n_cell$x, labels=n_cell$subclass_id_label) +
                     breaks = n_cell$x, labels=n_cell$supertype_id) +
  # breaks = n_cell$x, labels=n_cell$name) +
  theme_void() + 
  theme(axis.text.x = element_text(angle = 90, hjust=1, vjust=0.5, size=4),
        axis.text.y = element_text(size=6, hjust=1, vjust=0.5),
        axis.title.y = element_text(size=8, hjust=1, vjust=0.5))

comb.plot <- flat_plot %>%
  insert_bottom(l2plot, height=0.05) %>%
  insert_bottom(ntplot, height=0.05) %>%
  insert_bottom(stplot, height=0.05) %>%
  insert_bottom(region, height = 0.3) %>%
  insert_bottom(ncell_plot, height = 0.3) %>%
  insert_bottom(mercell_plot, height = 0.3)

# For others
ncell_plot <-   ggplot() + 
  geom_text(data=n_cell,
            aes(x=x, y=y, label= n),
            size=2,hjust=1, vjust=0.5,
            angle=90)+ #,             direction='y')+
  ylab("scRNA-seq cells\nper supertype") + 
  theme_void() + 
  scale_x_continuous(limits = c(-1,n_leaves + 1), expand=c(0,0),
                     breaks = n_cell$x) +
  theme(axis.title.y = element_text(size=8, hjust=1, vjust=0.48))

comb.plot <- flat_plot %>%
  insert_bottom(l2plot, height=0.05) %>%
  insert_bottom(ntplot, height=0.05) %>%
  insert_bottom(region, height = 0.3) %>%
  insert_bottom(ncell_plot, height = 0.1)

#################
ggsave(comb.plot, file=file.path(outpath,paste0(prefix,"_st.dend.pdf")),height=4,width=10)
# ggsave(comb.plot, file=file.path(outpath,paste0(prefix,"_st.dend_id.pdf")),height=4,width=10)
# ggsave(comb.plot, file=file.path(outpath,paste0(prefix,"_st.dend_label.pdf")),height=4,width=10)
# save(flat_plot, l2plot, ntplot, stplot, region, ncell_plot, mercell_plot, 
#      file=file.path(outpath,paste0(prefix,"_dendplot.elements.Rda")))
# ggsave(l2plot, file=file.path(outpath,paste0(prefix,"_l2plot.pdf")),height=4,width=10)

############
## supertype markers INITIAL
############

cl.df <- cl.df %>% left_join(select(sc.df.v9,subclass_label,subclass.markers.combo))
cl.df <- cl.df %>% left_join(select(st.df.v9, 'top.markers (within subclass)', supertype_id_label))

select.cl <- cl.group[[prefix]]

cl.order <- dend_leaves$supertype_id


cl.mark <- cl.df %>% 
  filter(cl %in% select.cl) %>%
  select(supertype_id,'top.markers (within subclass)', subclass.markers.combo) %>%
  tidyr::pivot_longer(c('top.markers (within subclass)', subclass.markers.combo), names_to = "key", values_to = "markers") 
cl.mark <- left_join(data.frame(supertype_id=cl.order), cl.mark)
markers <- unique(unlist(strsplit(cl.mark %>% filter(supertype_id %in% dend_leaves$supertype_id) %>% pull(markers), ",")))
write.csv(markers, file=file.path(outpath,paste0(prefix,"_st_markers.csv")))

sub.cl.df <- cl.df %>% 
  filter(cl %in% select.cl) %>%
  select(supertype_id, supertype_id_label, 'top.markers (within subclass)', subclass.markers.combo) %>% 
  group_by(supertype_id) %>% 
  slice(1) %>%
  arrange(match(supertype_id, cl.order))

ref.set = "10X_cells_v3"
sub.anno <- anno.df.all %>% filter(cl %in% select.cl)
sub.anno <- sub.anno %>% 
  left_join(select(clus.df, cl, #cluster_label, cluster_id, 
                   cluster_color), by=c("cl"="cl")) %>%
  #rename(cluster_color=color) %>%
  left_join(select(sup.df, supertype_id, supertype_color)) %>%
  filter(platform == ref.set)
sub.anno$sample_name = sub.anno$sample_id
sub.anno$supertype_label = sub.anno$supertype_id_label

sub.mat <- as.matrix(get_cols(comb.dat$dat.list[[ref.set]], cols=sub.anno$sample_id, rows=markers))

go <-dend_leaves$supertype_id

org.data.df = cbind(sample_name=sub.anno$sample_id, as.data.frame(t(sub.mat)))
g=group_dot_plot(data=org.data.df, 
                 anno=sub.anno, 
                 grouping="supertype", 
                 group_order = go,
                 genes=row.names(sub.mat),
                 log_scale=FALSE, 
                 fill_stat="mean", 
                 #colorset=c("gray90","orange","orangered","red3"),
                 colorset=c("gray90","orange","orangered","red2","red4"),
                 label_height=10, rotate_counts=TRUE)

g <- flat_plot %>% insert_bottom(g, height = 16)
ggsave(g, file=file.path(outpath,paste0(prefix,".ALL.subsup.markers.pdf")),height=20,width=10)


############
## supertype markers FINAL
############

sub.markers <- read.csv(paste0("/path/to/",prefix,"_st_markers_FIN.csv"), header=F)
markers <- sub.markers$V1
# markers[duplicated(markers)]

sub.mat <- as.matrix(get_cols(comb.dat$dat.list[[ref.set]], cols=sub.anno$sample_id, rows=markers))

org.data.df = cbind(sample_name=sub.anno$sample_id, as.data.frame(t(sub.mat)))
sub.anno$supertype_id <- dend_leaves$x[match(sub.anno$supertype_id_label, dend_leaves$name)]
g=group_dot_plot(data=org.data.df, 
                 anno=sub.anno, 
                 grouping="supertype", 
                 group_order = dend_leaves$x,
                 genes=row.names(sub.mat),
                 log_scale=FALSE, 
                 fill_stat="mean", 
                 show_legend = T,
                 #colorset=c("gray90","orange","orangered","red3"),
                 colorset=c("gray90","orange","orangered","red2","red4"),
                 label_height=20, show_counts = FALSE,
                 rotate_counts = FALSE)

# cp2 <- flat_plot %>%
#   insert_bottom(l2plot, height=0.05) %>%
#   insert_bottom(ntplot, height=0.05) %>%
#   insert_bottom(region, height = 0.3) %>%
#   insert_bottom(ncell_plot, height = 0.1) %>%
#   insert_bottom(g, height=10)
# ggsave(cp2, file=file.path(outpath,"st.dend.subsup.markers.pdf"),height=10,width=6, useDingbats=FALSE)

ggsave(g, file=file.path(outpath,paste0(prefix,".subsup.markers.pdf")),height=14,width=12, useDingbats=FALSE)

