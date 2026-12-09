# HY_EA_Rev_Fig_S4.R
# Extended Data Fig. 4b-c: co-expression of neuropeptides and transcription factors; classifier accuracy.
#
# Part of the HY-EA analysis code (Allen Institute; MATLAB + R) accompanying
# Kim et al., "Molecular and functional cell-type organization of the
# hypothalamus and extended amygdala".
# External data paths appear as placeholders ("path/to/...") - edit them to
# your local paths. Scripts are section-based / run interactively and share a
# workspace; see README for the recommended run order.

library(matrixStats)

load("cl.stats.list.rda")
load("np.markers.rda")
load("cl.group.rda")
select.cl = cl.group$`HY-EA`
select.cl.list = sapply(cl.stats.list$cl.means, function(x)intersect(colnames(x), cl.df.HY_EA$cl))

HY_EA.np.all = matrix(0,nrow = length(np.markers), ncol = length(select.cl))
rownames(HY_EA.np.all) = np.markers
colnames(HY_EA.np.all) = select.cl
HY_EA.cl.means.np.v3 = as.data.frame(HY_EA.np.all)
HY_EA.np.v3 = as.data.frame(HY_EA.np.all)
sdx = match(select.cl.list$'10X_cells_v3',select.cl)
tmp <- cl.stats.list$cl.means.list$'10X_cells_v3'[np.markers,select.cl.list$'10X_cells_v3']
HY_EA.cl.means.np.v3[,sdx] = tmp
HY_EA.cl.means.np.v2 = as.data.frame(HY_EA.np.all)
HY_EA.np.v2 = as.data.frame(HY_EA.np.all)
sdx = match(select.cl.list$'10X_cells_v2',select.cl)
tmp <- cl.stats.list$cl.means.list$'10X_cells_v2'[np.markers,select.cl.list$'10X_cells_v2']
HY_EA.cl.means.np.v2[,sdx] = tmp

thr.means = 3
for (i in 1:nrow(HY_EA.np.v3)) {
  HY_EA.np.v3[i,which(HY_EA.cl.means.np.v3[i,] > thr.means)] = 1
  HY_EA.np.v2[i,which(HY_EA.cl.means.np.v2[i,] > thr.means)] = 1
  HY_EA.np.all[i,which(HY_EA.np.v2[i,]+HY_EA.np.v3[i,] > 0)] = 1
}

cl.freq = colSums(HY_EA.np.all)
hh <- hist(cl.freq, breaks = c(-0.5:(max(cl.freq)+0.5)), freq = FALSE)

write.csv(hh$density, file = "np.markers.cl.prob.csv")

####################################################################################
GOI <- c("Lhx1","Lhx2","Lhx5","Lhx6","Lhx8","Lhx9","Isl1","Lmx1a","Lmx1b")
HY_EA.np = matrix(0,nrow = length(GOI), ncol = length(select.cl))

rownames(HY_EA.np) = GOI
colnames(HY_EA.np) = select.cl
HY_EA.cl.means.np.v3 = as.data.frame(HY_EA.np)
HY_EA.np.v3 = as.data.frame(HY_EA.np)
sdx = match(select.cl.list$'10X_cells_v3',select.cl)
tmp <- cl.stats.list$cl.means.list$'10X_cells_v3'[GOI,select.cl.list$'10X_cells_v3']
HY_EA.cl.means.np.v3[,sdx] = tmp
HY_EA.cl.means.np.v2 = as.data.frame(HY_EA.np)
HY_EA.np.v2 = as.data.frame(HY_EA.np)
sdx = match(select.cl.list$'10X_cells_v2',select.cl)
tmp <- cl.stats.list$cl.means.list$'10X_cells_v2'[GOI,select.cl.list$'10X_cells_v2']
HY_EA.cl.means.np.v2[,sdx] = tmp

thr.means = 2
for (i in 1:nrow(HY_EA.np.v3)) {
  HY_EA.np.v3[i,which(HY_EA.cl.means.np.v3[i,] > thr.means)] = 1
  HY_EA.np.v2[i,which(HY_EA.cl.means.np.v2[i,] > thr.means)] = 1
  HY_EA.np[i,which(HY_EA.np.v2[i,]+HY_EA.np.v3[i,] > 0)] = 1
}

cl.freq = colSums(HY_EA.np)
length(which(cl.freq>0))/length(select.cl)*100

####################################################################################
load("comb.accuracy.rda")
table(comb.accuracy$level)
table(comb.accuracy$cat)
cl.levels <- c("cl","supertype","subclass")
cat.levels <- c("all","np","tf")

ind_cl <- 1; ind_cat <- 1;
tmp <- comb.accuracy %>% filter(level %in% cl.levels[ind_cl]) %>% filter(cat %in% cat.levels[ind_cat])
mean(tmp$accuracy)
std(tmp$accuracy)
