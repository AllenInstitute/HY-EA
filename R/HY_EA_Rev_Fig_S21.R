# HY_EA_Rev_Fig_S21.R
# Extended Data Fig. 17: forebrain MERFISH QC, subclass composition along the anterior-posterior axis, and violin plots (17c; cell numbers for 17a-b).
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

setnames(merfish.anno.M,
         c("CDM_class_name","CDM_subclass_name","CDM_supertype_name","CDM_cluster_name"),
         c("class_id_label","subclass_id_label","supertype_id_label","cluster_id_label"))
setnames(merfish.anno.F,
         c("CDM_class_name","CDM_subclass_name","CDM_supertype_name","CDM_cluster_name"),
         c("class_id_label","subclass_id_label","supertype_id_label","cluster_id_label"))

fname_m <- "MERFISH.M"
tmp.AP = read.csv("AP_location_est_M.csv", header = TRUE)
merfish.anno <- merfish.anno.M
fname_m <- "MERFISH.F"
tmp.AP = read.csv("AP_location_est_F.csv", header = TRUE)
merfish.anno <- merfish.anno.F

AP.loc = tmp.AP[tmp.AP$AP_gropus>0,]
merfish.anno$cell_id = rownames(merfish.anno)
colnames(merfish.anno) <- gsub("3D", "", colnames(merfish.anno))

merfish.anno <- merfish.anno %>% left_join(class.df[,c("class_id_label", "class_id")]) %>% 
  left_join(sclass.df[,c("subclass_id_label", "subclass_id")]) %>% 
  left_join(sup.df[,c("supertype_id_label", "supertype_id")]) %>% 
  left_join(clus.df[,c("cluster_label", "cluster_id")], by=c("cluster_id_label"="cluster_label"))

merfish.anno_F <- merfish.anno %>% filter(class_id %in% select.class.HY_EA)

####################################################################################
# Plots (Data QC)
library(ggfun)
library(matrixStats)
library(hrbrthemes)
library(viridis)

ggplot(merfish.anno_F, aes(x=subclass_id_label, y=n_genes_by_counts, fill=subclass_id_label)) +
  geom_violin(width=1, linewidth=0.5) +
  # geom_boxplot(width=0.1, color="grey", alpha=0.2) +
  scale_fill_viridis(discrete = TRUE) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  scale_fill_manual(values=sclass.df$subclass_color[match(select.sc.HY_EA,sclass.df$subclass_id)]) +
  # ggtitle("A Violin wrapping a boxplot") +
  xlab("subclass_id_label") 

ggplot(merfish.anno_F, aes(x=subclass_id_label, y=flat_CDM_cluster_avg_correlation, fill=subclass_id_label)) +
  geom_violin(width=1, linewidth=0.5) +
  # geom_boxplot(width=0.1, color="grey", alpha=0.2) +
  scale_fill_viridis(discrete = TRUE) +
  theme_ipsum() +
  theme(legend.position="none",
        plot.title = element_text(size=11, family = "Arial"),
        axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1,size=8, family = "Arial")) +
  scale_fill_manual(values=sclass.df$subclass_color[match(select.sc.HY_EA,sclass.df$subclass_id)]) +
  # ggtitle("A Violin wrapping a boxplot") +
  xlab("subclass_id_label") 

##########################################################################################
# Relative distribution of subclass (averaged)
AP_gropus = sort(unique(AP.loc$AP_gropus))
sc.all = sort(unique(merfish.anno_F$subclass_id_label))
num.sc = matrix(0, nrow = length(sc.all), ncol = length(AP_gropus))
rownames(num.sc) = sc.all
colnames(num.sc) = AP_gropus
prop.sc = as.data.frame(num.sc)
for (i in 1:length(AP_gropus)) {
  temp.anno <- merfish.anno_F %>% filter(section %in% AP.loc$section[AP.loc$AP_gropus == i]) %>%
    group_by(subclass_id_label) %>% summarise(n=n())
  sdx = match(temp.anno$subclass_id_label,sc.all)
  num.sc[sdx,i] = temp.anno$n
  prop.sc[,i] = num.sc[,i]/sum(num.sc[,i])*100
}
write.csv(prop.sc, file = paste0("prop.sc_",fname_m,".csv"))
