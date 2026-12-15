# Modified from scrattch.mapping (mapping functions of R/HANN.R, commit d722c0c), (c) Allen Institute, licensed under GPL-3.
# Changed for the HY-EA analyses (Kim et al.), 2023-2026. See third_party/README.md and third_party/LICENSE.
##
# HKNN_util.R : utility function for Hierarchical Approximate Nearest Neighbor mapping
# 
# - changkyul@alleninstitute.org
#
library(ggplot2)
library(Matrix)
#library(Seurat)
library(dplyr)
library(data.table)
library(rhdf5)
library(scrattch.hicat)
library(arrow)

source("/code/markers.parquet_cloud.R")
source("/code/map_knn_cloud.R")


#
# How to Use
#
# query.dat[gene x cell]
#
update_select.markers_cl.dat <- function(train.list) {
   markers = c()
   Nnodes = length(train.list$marker_index)
   for (i in 1:Nnodes) {
      i.markers = train.list$marker_index[[i]]$marker_tree
      i.Nmarkers = length(i.markers)
      markers = union(markers, i.markers)
      Nmarkers = length(markers)
   }
   print(paste0("select.markers are updated :", Nmarkers, "/", length(train.list$select.markers)))
   train.list$select.markers = markers
   train.list$cl.dat = train.list$cl.dat[match(markers, rownames(train.list$cl.dat)),]
   return(train.list)
}

create_initial_df_old <- function(in_sample_name, in_best.cl=NA) {
   N = length(in_sample_name)
   out.df = data.frame(sample_id= in_sample_name, 
                best.cl  = rep(in_best.cl, N),
                prob     = rep(1.0, N),
                avg.dist = rep(0.0, N),
                avg.cor  = rep(0.0, N),
                cl       = rep(in_best.cl, N))
   rownames(out.df) = in_sample_name
   return(out.df)
}

create_initial_df <- function(in_sample_name, in_best.cl=NA) {
   N = length(in_sample_name)
   out.df = data.frame(sample_id= in_sample_name, 
                cl  = rep(in_best.cl, N),
                dist = rep(0.0, N),
                path.cor = rep(0.0, N))
   rownames(out.df) = in_sample_name
   return(out.df)
}

create_initial_membership <- function(in_sample_name, ancestor) {
   Nlevel = ncol(ancestor) 
   Ng = rep(0, Nlevel)
   for (i in 2:Nlevel) Ng[i] = length(unique(ancestor[, i]))
   cumNg = cumsum(Ng)
   names(cumNg) = colnames(ancestor)

   Nsample = length(in_sample_name)
   membership.df = data.frame( cor  = matrix(0, Nsample, cumNg[Nlevel]), 
                            prob = matrix(1, Nsample, cumNg[Nlevel]) )
   return(membership.df)
}   

###
# ancestral marker
###
select_ancestor_markers <- function(nlvl, marker_index, ancestor) {

   out <- list()
   for (ll in 1:nrow(ancestor)) {
      markers = c()
      nn.str = ''
      i = 1
      while (i < nlvl) {
         nn = paste0(nn.str, ancestor[ll, i])
         if (nn %in% names(marker_index)) {
            markers = union(markers, marker_index[[nn]]$marker_tree)
         } else {
            print(paste0("markers are not calculated for ", nn))
         }
         nn.str = paste0(nn, ":")
         i=i+1
      }
      out[[as.character(ancestor[ll, nlvl])]] = markers
   }
   return(out) 
}

cor_ancestor_markers <- function( qdat, assigned.df, train.cl.dat, ancestor_markers) {
   cl = assigned.df$cl
   names(cl) = assigned.df$sample_id
   out <- rep(0, length(cl))
   names(out) = names(cl)
   for (i in 1:length(cl)) {
      i.cl = as.character(cl[i])
      i.idx = match(i.cl, colnames(train.cl.dat))
      if (is.na(i.idx)) {
         print(paste("cor_ancestor_marker", i, i.cl, i.idx))
         out[i] = NA
      } else {
      cl.markers = intersect(ancestor_markers[[i.cl]], 
                             intersect(rownames(qdat), rownames(train.cl.dat)))
      out[i] = cor(qdat[cl.markers, i], train.cl.dat[cl.markers, i.idx])
      }
   }

   return(out) 
}


call_ANN_cl <- function(iter_i, lvl, index.bs, qdat, prev.df, ancestor, blocksize=50000, mc.cores=10) {
   if (length(index.bs)==1 && is.na(index.bs)) { #no index
      out.df = prev.df
      # propagate best.cl to leaf level 
      # out.df$cl = out.df$best.cl
   } else {
      if (ncol(index.bs$cl.dat)==0) { # no index
         out.df = prev.df
         # propagate best.cl to leaf level 
         # out.df$cl = out.df$best.cl
      } else {
         out.df = map_cells_knn( topk=1, qdat, cl.dat=index.bs$cl.dat, train.index=index.bs$index, method="cor", batch.size=blocksize, mc.cores=1 )
         #out.df$prob = prev.df$prob * out.df$prob
      }
   }
   ancestor.df = as.data.frame(ancestor)
   out.df$cl = ancestor.df[match(out.df$cl, ancestor.df[, ncol(ancestor.df)]), (lvl+1)]
   return(out.df)
}


call_membership_cl <- function(lvl, index.bs, qdat, membership.df, ancestor, blocksize=50000, mc.cores=10, topk=3) {
   
   if (length(index.bs)==1 && is.na(index.bs)) { #no index
      out.df = membership.df
      # propagate best.cl to leaf level 
      # out.df$cl = out.df$best.cl
   } else {
      if (ncol(index.bs[[1]]$cl.dat)==0) { # no index
         out.df = membership.df
         # propagate best.cl to leaf level 
         # out.df$cl = out.df$best.cl
      } else {
         # knn mapping
         print(paste0("calling map_cells_knn_bs, with topk",  topk))
         tmp = map_cells_knn( topk=topk, qdat, cl.dat=index.bs$cl.dat, train.index=index.bs, method="cor", batch.size=blocksize, mc.cores=mc.cores )
         tmp.df = tmp$map.freq
         print("check tmp and tmpdf")
         rownames(tmp.df) = tmp.df$sample_id

         # order by qdat
         out.df = tmp.df[colnames(qdat),] 
         # hierarchical level by cl
         # prob that reaches to the node in level lvl. (indepent assumption)
         out.df$prob = prev.df$prob * out.df$prob
      }
   }
   ancestor.df = as.data.frame(ancestor)
   out.df$cl = ancestor.df[match(out.df$cl, ancestor.df[, ncol(ancestor.df)]), (lvl+1)]
   #out.df$cl = ancestor[match(out.df$best.cl, ancestor[, ncol(ancestor)]), (lvl+1)]
   return(out.df)
}

predict_HKNN_cl <- function(lvl, iter_i, marker_index, query, assigned.df, children, ancestor, nodestr="", topk) {

   # initialize output
   out.df = assigned.df 

   assigned = assigned.df$cl
   names(assigned) = rownames(assigned.df)

   groups = unique(assigned)
   # for each group
   for (gg in groups) {
      nn.lvl = lvl
      nn = paste0(nodestr, gg)
      nn.sample   = names(assigned)[which(assigned == gg)]
      nn.children = children[[nn]]
      if ( nn %in% names(marker_index) && 
           # Check if file is not missing 
           # No further need for further partitioning
           !is.na(marker_index[[nn]]$index_tree) &&
           !is.na(marker_index[[nn]]$marker_tree) &&
           # Note: <NA> shows up as length 1, not length 0
           # length(marker_index[[nn]]$marker_tree)>0 && 
           !is.null(marker_index[[nn]]$marker_tree) ) {
         if (is.null(children[[nn]]) || any(is.na(children[[nn]]))) {       # no children
            nn.assigned.df = assigned.df[nn.sample, ] 
         } else {                             # more than 1 children
            nn.indices   = marker_index[[nn]]$index_tree[[iter_i]]
            nn.markers   = marker_index[[nn]]$marker_tree
            gdx = match(nn.markers, rownames(query))
            sdx = match(nn.sample, colnames(query))
            
            nn.query     = query[gdx, sdx]
            if (length(nn.sample)==1) {
               nn.query = matrix(nn.query, ncol=1, dimnames=list(nn.markers, nn.sample)) 
            }
            nn.assigned.df  = call_ANN_cl (iter_i, lvl=nn.lvl, nn.indices, nn.query, assigned.df[nn.sample,], ancestor, topk) 
            nn.nodestr  = paste0(nn, ":")
            nn.assigned.df  = predict_HKNN_cl (lvl=nn.lvl+1, iter_i, marker_index, query, nn.assigned.df, children, ancestor, nn.nodestr, topk) 
         }
         out.df[nn.sample,] = nn.assigned.df[nn.sample,]
      } else {
         out.df[nn.sample,] = assigned.df[nn.sample,]
      }
   }
   return(out.df)
}

predict_HKNN_cl_bs <- function (query, train.list, marker_index, iter=100, mc.cores=5, method="cor", topk=1) 
{
   require(doMC)
   require(foreach)

   iter = min(iter, length(marker_index[[1]]$index_tree))
   mc.cores = min(mc.cores, iter)
   registerDoMC(cores=mc.cores)
   library(data.table)
   ##map.list <- list()
   ##for (i in 1:iter) {
   map.list <- foreach(i=1:iter, .combine="c") %dopar% {
      cat('\r', 'iter', i, '/', iter)
      assigned.df = create_initial_df(colnames(query), "root") 
      assigned.df = predict_HKNN_cl( lvl=1, iter_i=i, marker_index,  
                              query, 
                              assigned.df, 
                              children = train.list$children, 
                              ancestor = train.list$ancestor, 
                              nodestr = "", topk )
      assigned.df$cl = replace_subclass_by_cl (assigned.df$cl, train.list$cl.df)

      if ("ancestor_markers" %in% names(train.list) && train.list$nlvl>2) {
         assigned.df$path.cor = cor_ancestor_markers(query, assigned.df, train.list$cl.dat, train.list$ancestor_markers)
      } else {
         assigned.df$path.cor = NA
      }
      assigned.df = add_labels (assigned.df, train.list$cl.df)
      list(assigned.df)
   ##   map.list[[i]] = list(assigned.df)
   }
   
   map.df = rbindlist(map.list)
   map.df = map.df %>% group_by(sample_id, cl) %>% summarize(freq=n(),dist = mean(dist), path.cor=mean(path.cor))
   map.df$freq = map.df$freq/iter
   best.map.df = map.df %>% group_by(sample_id) %>% summarize(best.cl= cl[which.max(freq)],prob=max(freq), avg.dist = dist[which.max(freq)], avg.path.cor=path.cor[which.max(freq)])

   if(method=="cor"){
      best.map.df = best.map.df%>% mutate(avg.cor = 1 - avg.dist^2/2)
   }

   best.cl = best.map.df$best.cl
   names(best.cl) = best.map.df$sample_id
   avg.cor = best.map.df$avg.cor
   names(avg.cor) = best.map.df$sample_id
   best.map.df$cor.zscore = z_score(list(best.cl), avg.cor)

   return(list(map.freq=map.df, best.map.df = best.map.df))
}


predict_fuzzy_HKNN_cl <- function(lvl, query, membership.df, children, ancestor, nodestr="") 
{

if (0) {
   Nlevel = ncol(ancestor) 
   Ng = rep(0, Nlevel)
   for (i in 2:Nlevel) Ng[i] = length(unique(ancestor[, i]))
   cumNg = cumsum(Ng)
   names(cumNg) = colnames(ancestor)

   Nsample = ncol(query)
   membership.df = data.frame( sample_id, cor, prob )
}   

   print(paste("==== ", nodestr))
   node.str = nodestr 
   groups = unique(ancestor[, lvl])
   for (gg in groups) {
      gg.lvl = lvl
      print(gg)
      gg.str = paste0(nodestr, gg)
      gg.sibling = unique(ancestor[, gg.lvl+1]) 
      if (gg.str %in% names(marker_index) && !is.na(marker_index[[gg.str]]$marker_tree)) {
         if (is.null(children[[gg.str]]) || is.na(children[[gg.str]])) {       # no children
            gg.membership.df = membership.df[, gg.sibling] 
         } else {                             # more than 1 children
            gg.indices   = marker_index[[gg.str]]$index_tree
            gg.markers   = marker_index[[gg.str]]$marker_tree
            gg.query     = query[gg.markers, ]
         }

         gg.membership.df  = call_membership_cl (lvl=gg.lvl, gg.indices, gg.query, membership.df, ancestor, topk=3) 
         gg.nodestr  = paste0(gg.str, ":")
         gg.membership.df  = predict_fuzzy_HKNN_cl (lvl=gg.lvl+1, query, membership.df, children, ancestor, gg.nodestr) 

         out.df[, gg.sibling] = gg.membership.df[, gg.sibling]
      } else {
         out.df[, gg.sibling] = gg.membership.df[, gg.sibling]
      }
   }
   return(out.df)
}


run_predict_fuzzy_HKNN_cl <- function (query, train.list) {

   #initialize output as all 'node' and run
   membership.df = create_initial_membership(colnames(query), train.list$ancestor) 

   assigned.df = predict_fuzzy_HKNN_cl( lvl=1,
                              query, 
                              membership.df, 
                              children = train.list$children, 
                              ancestor = train.list$ancestor, 
                              nodestr="" )

   #assigned.df$cl = replace_subclass_by_cl (assigned.df$cl, train.list$cl.df)

   if ("ancestor_marker" %in% names(train.list)) {
      assigned.df$cor = cor_ancestor_markers(query, assigned.df, train.list$cl.dat, train.list$ancestor_markers)
   }

   assigned.df = add_labels (assigned.df, train.list$cl.df)
   return(assigned.df)
}


mapping_summary <- function(qdat.mapped, FN=NA) {

   Nblocks = nrow(qdat.mapped)
   map.freq.all = c()
   for (i in 1:Nblocks) map.freq.all = rbind(map.freq.all, data.frame(qdat.mapped[i,1]))

   best.map.df.all = c()
   for (i in 1:Nblocks) best.map.df.all = rbind(best.map.df.all, data.frame(qdat.mapped[i,2]))

   summary = list()
   summary$map.freq = map.freq.all
   summary$best.map.df = best.map.df.all

   return(summary)
}

mapping_on_taxonomy <- function ( query.dat, marker_index, train.list, 
                               blocksize=5000, mc.cores=5, method='cor', iter=100, topk=1, 
                               flag.serial=TRUE, flag.parallel=FALSE, flag.fuzzy=FALSE )
{
   print(paste0("Mapping by block(", blocksize, ")...."))
   qdat = query.dat[intersect(rownames(query.dat), train.list$all.markers), ]
   if (flag.serial) {
      assigned = mapping_by_block_serial ( qdat, marker_index, train.list, blocksize=blocksize, mc.cores=mc.cores, 
                                           method=method, iter=iter, topk=topk, flag.fuzzy=flag.fuzzy ) 
   } else {
      flag.parallel = TRUE
      if (flag.parallel){
         assigned = mapping_by_block_parallel ( qdat, marker_index, train.list, blocksize=blocksize, mc.cores=mc.cores, 
                                                method=method, iter=iter, topk=topk, flag.fuzzy=flag.fuzzy ) 
      }
   }

   if (length(class(assigned))==2) assigned = mapping_summary(assigned)
   return(assigned)
}

mapping_by_block_serial <- function ( query.dat, marker_index, train.list, blocksize=10000, mc.cores=7, method="cor", iter, topk=1, flag.fuzzy=FALSE ) 
{
   require(doMC)
   # require(foreach)
   mc.cores=mc.cores
   registerDoMC(cores=mc.cores)

   #print(paste0(" getting marker_index from", train.list$MI_FN))
   #print("....")
   #load(train.list$MI_FN)
   print(".... marker_index ready!")
   
   qdat = query.dat[intersect(rownames(query.dat), train.list$all.markers), ]
   Nsample = ncol(qdat)
   nblk = ceiling(Nsample/blocksize)
   assigned <- c()
   for (i in 1:nblk) {
      istart = blocksize*(i-1) + 1
      istop  = blocksize*i
      if (istop > Nsample) istop=Nsample
      print(paste0("block ", i, "/", nblk ))
      idat = as.matrix(qdat[, istart:istop])
         
      iassigned = predict_HKNN_cl_bs(idat, train.list, marker_index, iter=iter, mc.cores=mc.cores, method=method, topk)
      assigned = rbind(assigned, iassigned)
   }
   return(assigned)
}


mapping_by_block_parallel <- function ( query, marker_index, train.list, blocksize=10000, iter=100, mc.cores=7, method="cor", topk=1,  flag.fuzzy=FALSE, tmpdir="./mapping_tmp" ) 
{

   #print(paste0(" getting marker_index from", train.list$MI_FN))
   #print("....")
   #load(train.list$MI_FN)
   print(".... marker_index ready!")

   require(doMC)
   # require(foreach)
   mc.cores=mc.cores
   registerDoMC(cores=mc.cores)
         
   qdat = query.dat[intersect(rownames(query.dat), train.list$all.markers), ]
   Nsample = ncol(qdat)
   nblk = ceiling(Nsample/blocksize)

   #assigned <- c()
   assigned <- foreach (i=1:nblk, .combine='rbind') %dopar% {
      istart = blocksize*(i-1) + 1
      istop  = blocksize*i
      if (istop > Nsample) istop=Nsample
      print(paste("block", i, istart, istop))
      idat = as.matrix(qdat[, istart:istop])
         
      if (flag.fuzzy) {
         iassigned = predict_fuzzy_HKNN_cl_bs(idat, train.list, marker_index, mc.cores=mc.cores, topk)
      } else {
         iassigned = predict_HKNN_cl_bs(idat, train.list, marker_index, iter=iter, mc.cores=mc.cores, method=method, topk)
      }
      iassigned
   }
   return(assigned)
}


call_ANN <- function(index.bs, qdat, prev) {

   if (length(index.bs)==1 && is.na(index.bs)) { #no index
      out = prev
   } else {
      if (ncol(index.bs[[1]]$cl.dat)==0) { # no index
         out = prev
      } else {
         tmp = map_cells_knn_bs( qdat, train.index.bs=index.bs, method="cor" )
         tmp.cl = tmp$best.map.df$best.cl
         names(tmp.cl) = tmp$best.map.df$sample_id
         out = tmp.cl[colnames(qdat)] # order by qdat
      }
   }
   return(out)
}


#' Ancestor look up table
#' Reorders cl.df to have root column in front of existing columns
#'
#' @param cl.df (Cluster level dataframe)
#' @param nlvl (Node levels used in hierarchical clustering)
#'
#' @return cl.df (Cluster level dataframe)
#' @export
#'
#' @examples
look_up_ancestor <- function(cl.df, nlvl=3) {
   library(dplyr)

   if (nlvl == 3) {
      if ("class_label" %in% colnames(cl.df) && "subclass_label" %in% colnames(cl.df)) {
         ancestor = cl.df %>% select(class_label, subclass_label, cl) %>% 
                        mutate(level1=class_label, level2=subclass_label, level3=cl) %>% 
                        select (level1, level2, level3)
      }
      ancestor$level0 = rep("root", nrow(ancestor))
      out = ancestor[, c(4,1,2,3)]
   }
   if (nlvl == 2) {
      if ("class_label" %in% colnames(cl.df)) {
         ancestor = cl.df %>% select(neighborhood, cl) %>% 
                        mutate(level1=neighborhood, level2=cl) %>% 
                        select (level1, level2)
      }
      ancestor$level0 = rep("root", nrow(ancestor))
      out = ancestor[, c(3,1,2)]
   }
   if (nlvl == 1) {
      ancestor = cl.df %>% select(cl) %>% 
                        mutate(level1=cl) %>% 
                        select (level1)
      ancestor$level0 = rep("root", nrow(ancestor))
      out = ancestor[, c(2,1)]
   }

   ancestor = as.data.frame(ancestor)
   print("ancestor  LUT is set")
   return(out) 
}


#' Children look up table
#'
#' {
#'   "root" : ["n1", "n2", ...],
#'   "root:n1" : ["s1", "s2", ...],
#'   "root:n1:s1" : ["c1", "c2", "c3", ...]
#'   "root:n1:s1:c1" : NA,
#'   ...
#' }
#'
#' @param cl.df (Cluster level dataframe)
#' @param nlvl (Node levels used in hierarchical clustering)
#'
#' @return children LUT (flat LUT with keys containing node levels delimited by ':')
#' @export
#'
#' @examples
look_up_children <- function(cl.df, nlvl=3) {

   children <- list()

   if (nlvl == 3) {
     if ("class_label" %in% colnames(cl.df) && "subclass_label" %in% colnames(cl.df)) {
       # root / class_label / subclass_label / cluster 
       nodestr = "root" 
       classes = unique(cl.df$class_label)
       children[[nodestr]] = classes
       for (nn in classes) {
         nn.str = paste0(nodestr, ":", nn)
         #print(nn.str)
         nn.cl.df = cl.df %>% filter(class_label == nn)
         nn.subclasses = unique(nn.cl.df$subclass_label)
         children[[nn.str]] = nn.subclasses
   
         for (ss in nn.subclasses) {
            ss.str = paste0(nn.str, ":", ss)
            #print(ss.str)
            ss.cl.df = nn.cl.df %>% filter(subclass_label == ss)
            ss.cls = unique(nn.cl.df$cl)
            children[[ss.str]] =ss.cls
         
            for (cc in ss.cls) {
               cc.str = paste0(ss.str, ":", cc)
               children[[cc.str]] = NA
            }
         }
       }
     }
   }

   if (nlvl == 2) {
      if ("class_label" %in% colnames(cl.df)) {
         # root / class(group) / cluster(cl)
         nodestr = "root" 
         groups = unique(cl.df$class_label)
         children[[nodestr]] = groups

         for (ss in groups) {
            ss.str = paste0(nodestr, ":", ss)
            #print(ss.str)
            ss.cl.df = cl.df %>% filter(class_label == ss)
            ss.cls = unique(ss.cl.df$cl)
            children[[ss.str]] =ss.cls
      
            for (cc in ss.cls) {
               cc.str = paste0(ss.str, ":", cc)
               children[[cc.str]] = NA
            }
         }
      }
   }

   if (nlvl == 1) {
      # root / cluster(cl)
      nodestr = "root" 
      cls = unique(cl.df$cl)
      children[[nodestr]] = cls

      for (cc in cls) {
         cc.str = paste0(nodestr, ":", cc)
         children[[cc.str]] = NA
      }
   }

   print("children LUT is set")
   return(children) 
}


#' Update marker index 
#'
#' @param nn.str (Node string indicating hierarchical clustering level)
#' @param lvl (Node level in hierarchical clustering)
#' @param nlevel (Max level)
#' @param pre.marker_index=NULL (Previous marker index used for loading cached marker genes)
#' @param query.genes (List of all genes in query)
#' @param train.dat (Ngene X Ncell reference data)
#' @param cl.df (Cluster level dataframe)
#' @param marker_index (Previous marker index. Empty list() from root.)
#' @param mc.cores=10 (Number of cores for parallization)
#' @param div_thr=5 (Divide threshold per node expansion)
#' @param de.dir (Dataset file name)
#' @param subsample_pct (Proportion of cells to subsample)
#' @param top.n.genes=15 (Top genes to use for marker gene comparison)
#' @param n.group.genes=3000 (N group genes to use for DE comparison (???))
#' @param select.markers (Marker genes to use)
#' @param cl.bin (Cluster bins to use for DE comparison (???))
#' @param outdir (Output directory for index)
#'
#' @return Updated marker index
#' @export
#'
#' @examples
build_marker_index_cl <- function(nn.str, lvl, nlevel, pre.marker_index=NULL, 
                                  query.genes, train.dat,
                                  cl.df, marker_index, mc.cores, div_thr=5, de.dir, 
                                  subsample_pct, top.n.genes=15, 
                                  n.group.genes=3000, select.markers, cl.bin, outdir, 
                                  parallel.group.markers=FALSE, parallel.train.dat=FALSE)
{
   # Retrieve node name
   nn = get_last_field(nn.str, ":")

   # Subset dataframe to node level
   nn.cl.df = cl.df[cl.df[,lvl] == nn, ]

   # Retrieve cluster and "group" levels from cluster level dataframe
   # Access column by index with lvl+1 due to root being the first column and first level
   if (lvl==nlevel) {
      # Retrieve the cluster column
      nn.cl.group = nn.cl.df %>% select(lvl+1) 
      colnames(nn.cl.group) = c("cl")
      # Set "group" column to cluster column
      nn.cl.group = nn.cl.group %>% mutate(group = cl)
   } else {
      # Retrieve cluster and "group"
      nn.cl.group = nn.cl.df %>% select(nlevel+1, lvl+1) 
      colnames(nn.cl.group) = c("cl", "group")
   }

   # Retrieve unique "group" and cluster names
   nn.group = unique(nn.cl.group$group)
   nn.cl = unique(nn.cl.group$cl)
   print(paste0("@", lvl, "/", nlevel, "   ngroup=", length(nn.group), ", ncluster=", length(nn.cl)))

   # If no more children
   if (length(nn.group)==1  && length(nn.cl)==1) {
      marker_index[[nn.str]] = list(index_tree=NA, marker_tree=NA)
   } else {
      # Reformat node name by replacing '/' with '__' and ' ' with '+'
      nn.tmp = gsub("/", "__", gsub(" ", "+", gsub("  ", "++", nn)))
      
      # Set marker output file
      nn.markers.FN = paste0(outdir, "/marker.", nn.tmp, ".rda")
      
      # Set marker level output file
      nn.markers.level.FN = paste0(outdir, "/marker.", lvl, ".", nn.tmp, ".rda")
      
      # Save markers
      if (file.exists(nn.markers.FN)) {
         # Update marker level file with marker genes
         if (file.info(nn.markers.FN)$size > 0) {
            load(nn.markers.FN)
            save(nn.markers, file=nn.markers.level.FN)
         } else {
            nn.markers = NA
         }
      } else {
         # Clear output file
         system(paste("cat /dev/null >", nn.markers.FN))
         if (is.null(pre.marker_index)) {
            # No previous marker index. Select new marker genes.
            if (length(nn.cl) == length(nn.group)) {
               # Same number of clusters as groups
               nn.markers = select_markers_ds(de.dir, cl.bin, select.cl=nn.cl, top.n=top.n.genes, mc.cores=mc.cores)

            } else if (length(nn.group) > div_thr) {
               # More groups than div threshold
               gc()
               nn.markers = select_markers_groups(de.dir, nn.cl.group, genes=select.markers,
                                                  cl.bin, select.groups=nn.group, 
                                                  n.markers=top.n.genes, mc.cores=mc.cores, 
                                                  parallel.group.markers=parallel.group.markers
                                                  )
            } else {
               # Number of groups within div threshold
               nn.markers = select_markers_ds(de.dir, cl.bin, select.cl=nn.cl, top.n=top.n.genes, mc.cores=mc.cores)
            }
         } else {
            # Use previous markers for node level
            nn.markers = pre.marker_index[[nn.str]]$marker_tree
         }

         # Use only query gene (???)
         if (length(query.genes)==1 && !is.na(query.genes)) {
            nn.markers = intersect(nn.markers, query.genes)
         }
         save(nn.markers, file=nn.markers.FN)
         save(nn.markers, file=nn.markers.level.FN)
      }

      # Update marker index
      nn.markers = intersect(rownames(train.dat), nn.markers)

      # Retrieve cell indices for cluster
      nn.cl.idx  = match(intersect(colnames(train.dat), nn.cl), colnames(train.dat))

      # Subset training data to target genes and cells
      nn.dat = train.dat[nn.markers, nn.cl.idx]

      # Retrieve index
      nn.index = build_train_index_bs(nn.dat, method="cor", 
                                      fn=paste0(outdir, "/index.", nn.tmp), 
                                      sample.markers.prop=subsample_pct, mc.cores=mc.cores, 
                                      parallel.train.dat=parallel.train.dat)
      
      # Update index in marker index
      marker_index[[nn.str]] = list(index_tree=nn.index, marker_tree=nn.markers)
   }
   return(marker_index)
}


#' Build marker index node cluster level using DFS
#'
#' @param lvl (Node level in hierarchical clustering)
#' @param nlevel (Max level)
#' @param nodestr (String showing node hierarchy, delimited by :)
#' @param cl.df (Cluster level dataframe)
#' @param marker_index (Previous marker index. Empty list() from root.)
#' @param children (children LUT from build_marker_index_tree_cl)
#' @param pre.marker_index=NULL (Option selected with NOT rebuilding index if not NULL)
#' @param query.genes (List of all genes in query)
#' @param train.dat (Ngene X Ncell reference data)
#' @param mc.cores=10 (Number of cores for parallization)
#' @param div_thr=5 (Divide threshold per node expansion)
#' @param de.dir (Dataset file name)
#' @param subsample_pct (Proportion of cells to subsample)
#' @param top.n.genes=15 (Top genes to use for marker gene comparison)
#' @param n.group.genes=3000 (N group genes to use for DE comparison (???))
#' @param select.markers (Marker genes to use)
#' @param cl.bin (Cluster bins to use for DE comparison (???))
#' @param outdir (Output directory for index)
#'
#' @return Updated marker index
#' @export
#'
#' @examples
build_marker_index_node_cl <- function(lvl, nlevel, nodestr, cl.df, marker_index, children, 
                                       pre.marker_index=NULL, query.genes, train.dat, 
                                       mc.cores=10, div_thr=5, de.dir, subsample_pct, 
                                       top.n.genes=15, n.group.genes=3000,
                                       select.markers, cl.bin, outdir, 
                                       parallel.group.markers=FALSE, 
                                       parallel.train.dat=FALSE)
{
   # Retrieve groups
   if (lvl==1) {
      # Currently at root
      # lvl just needs to be not 1 for non-root layers.
      groups = "root"
   } else {
      # Retrieve nodes at current depth using substring
      # (Previous layer appended an ':' to end of nodestr)
      groups = children[[substr(nodestr, 1, nchar(nodestr)-1)]]
   }
   
   # print(groups)
   for (gg in groups) {
      # Update node string
      nn = paste0(nodestr, gg)
      nn.lvl = lvl

      # Check if next node has more children (next node already added by previous node)
      # Leaf nodes contain NA as child node
      if (!(length(children[[nn]])==1 && is.na(children[[nn]]))) {
         print(paste("group :", nn))
         # Create marker index
         marker_index = build_marker_index_cl(nn.str=nn, nn.lvl, nlevel, pre.marker_index, 
                                              query.genes, train.dat, cl.df, marker_index, 
                                              mc.cores, div_thr=div_thr, de.dir, 
                                              subsample_pct, top.n.genes, n.group.genes,
                                              select.markers, cl.bin, outdir, 
                                              parallel.group.markers=parallel.group.markers, 
                                              parallel.train.dat=parallel.train.dat)
         # Update node string for next layer
         nn.nodestr  = paste0(nn, ":")
         
         # Expand marker index tree with new marker index node using DFS
         marker_index = build_marker_index_node_cl(lvl=nn.lvl+1, nlevel, nodestr=nn.nodestr, 
                                                   cl.df, marker_index, 
                                                   children, pre.marker_index, query.genes, 
                                                   train.dat, mc.cores, div_thr=div_thr, 
                                                   de.dir, subsample_pct, 
                                                   top.n.genes, n.group.genes, select.markers, 
                                                   cl.bin, outdir, 
                                                   parallel.group.markers=parallel.group.markers, 
                                                   parallel.train.dat=parallel.train.dat)
      }
   }
   return(marker_index)
}


#' Build marker index tree cluster level
#'
#' @param train.list (List of train reference elements)
#' @param pre.train.list (Option selected with NOT rebuilding index if is.list)
#' @param query.genes (List of all genes in query)
#' @param outdir (Output directory for index)
#' @param div_thr=3 (Divide threshold per node expansion)
#' @param subsample_pct=0.9 (Proportion of cells to subsample)
#' @param top.n.genes=15 (Top genes to use for marker gene comparison)
#' @param n.group.genes=3000 (N group genes to use for DE comparison (???))
#' @param mc.cores=10 (Number of cores to use for parallelization)
#'
#' @return train list
#' @export
#'
#' @examples
build_marker_index_tree_cl <- function (
   train.list, 
   pre.train.list=NA, 
   query.genes=NA, 
   outdir, 
   div_thr=3, 
   subsample_pct=0.9, 
   top.n.genes=15, 
   n.group.genes=3000, 
   mc.cores=10, 
   parallel.group.markers=FALSE, 
   parallel.train.dat=FALSE)
{
   # Cluster hierarchy:
   # train.list$nlvl=4 : root / neighborhood / subclass / cluster 
   # train.list$nlvl=3 : root / subclass / cluster 
   # train.list$nlvl=2 : root / cluster 

   # nlevel ranges from 1 to 3, whereas train.list ranges from 2 to 4
   nlevel = train.list$nlvl-1

   # Flat lookup table
   # {
   #   "root" : ["n1", "n2", ...],
   #   "root:n1" : ["s1", "s2", ...],
   #   "root:n1:s1" : ["c1", "c2", "c3", ...]
   #   "root:n1:s1:c1" : NA,
   #   ...
   # }
   children = look_up_children(train.list$cl.df, nlevel)

   # Rearranges cl.df to have first column for "root"
   ancestor = look_up_ancestor(train.list$cl.df, nlevel)

   # Dataset file name
   de.dir = train.list$dsFN

   # cluster level bin used for DE (???)
   cl.bin = train.list$cl.bin
   
   # Toggle marker genes
   if (length(query.genes)==1 && is.na(query.genes)) {
      # Use all markers if query is empty
      select.markers = train.list$select.markers 
   } else {
      # Use markers that appear in query dataset
      select.markers = intersect(query.genes, train.list$select.markers)
   }

   # Retrieve train data (Ngene X Ncell)
   train.dat      = train.list$cl.dat
   
   # Retrieve reformatted cluster level dataframe
   cl.df.clean    = ancestor
   
   # Create folder for parquet files
   dir.create(outdir)
   save(children, ancestor, file=file.path(outdir, "Train.children.ancestor.rda"))

   # Toggle previous train list (Uses reflection by checking if pre.train.list is a list)
   if (is.list(pre.train.list)) {
      # Load previous marker index file (Option selected with NOT rebuilding index)
      tmp = load(pre.train.list$MI_FN)
      pre.marker_index = marker_index
      rm(marker_index)
   } else {
      # No previous marker index used (Option selected with rebuilding index)
      pre.marker_index = NULL
   }

   # Create marker index 
   marker_index = list()
   marker_index = build_marker_index_node_cl(lvl=1, nlevel, nodestr="", cl.df=cl.df.clean,
                                             marker_index, children, pre.marker_index, 
                                             query.genes, train.dat,
                                             mc.cores=mc.cores, div_thr=div_thr, de.dir, 
                                             subsample_pct, top.n.genes, n.group.genes, 
                                             select.markers, cl.bin, outdir, 
                                             parallel.group.markers=parallel.group.markers, 
                                             parallel.train.dat=parallel.train.dat)
   
   # List of marker genes
   all.markers = setdiff(unique(unlist(lapply(marker_index, function(x){x$marker_tree}))), NA)
   train.list$all.markers = all.markers
   train.list$children    = children
   train.list$ancestor    = ancestor
   train.list$MI_FN       = gsub("train.list.", "", train.list$TaxFN)
   
   # Save marker index to marker index file name
   save(marker_index, file=train.list$MI_FN)

   # Retrieve markers from ancestors
   train.list$ancestor_markers = select_ancestor_markers(train.list$nlvl,
                                                         marker_index,
                                                         ancestor)
   return(train.list)
}


###
#
###
replace_cl_by_label <- function (pred, cl.df) {
   mypred = pred
   cl.df = as.data.frame(cl.df)
   cl.number.idx = which(mypred %in% cl.df$cl)
   if (length(cl.number.idx) > 0) {
      mypred.num = mypred[cl.number.idx]
      mypred[cl.number.idx] = cl.df[match(mypred.num, cl.df$cl), "cluster_label"]
   }
   mypred
}


replace_label_by_cl <- function (pred, cl.df) {
   mypred = pred
   cl.df = as.data.frame(cl.df)
   cl.label.idx = which(mypred %in% cl.df$cluster_label)
   if (length(cl.label.idx) > 0) {
      mypred.lbl = mypred[cl.label.idx]
      mypred[cl.label.idx] = cl.df[match(mypred.lbl, cl.df$cluster_label), "cl"]
   }
   mypred
}


replace_subclass_by_cl <- function (pred, cl.df) {
   mypred = pred
   cl.df = as.data.frame(cl.df)
   if ("Level2_label" %in% colnames(cl.df)) {
      Level2_label.idx = which(mypred %in% cl.df$Level2_label)
      if (length(Level2_label.idx) > 0) {
         mypred.lbl = mypred[Level2_label.idx]
         mypred[Level2_label.idx] = cl.df[match(mypred.lbl, cl.df$Level2_label), "cl"]
      }
   }
   if ("subclass_label" %in% colnames(cl.df)) {
      subclass.label.idx = which(mypred %in% cl.df$subclass_label)
      if (length(subclass.label.idx) > 0) {
         mypred.lbl = mypred[subclass.label.idx]
         mypred[subclass.label.idx] = cl.df[match(mypred.lbl, cl.df$subclass_label), "cl"]
      }
   }
   mypred
}


add_labels <- function(in.df, cl.df) {
   pred.df = as.data.frame(in.df)
   cl.df = as.data.frame(cl.df)
   idx = match(pred.df$cl, cl.df$cl)
   if ("cluster_label" %in% colnames(cl.df)) pred.df$cluster_label = cl.df[idx, "cluster_label"]
   if ("subclass_label" %in% colnames(cl.df)) pred.df$subclass_label = cl.df[idx, "subclass_label"]
   if ("neighborhood" %in% colnames(cl.df)) pred.df$neighborhood = cl.df[idx, "neighborhood"]
   if ("class_label" %in% colnames(cl.df)) pred.df$class_label = cl.df[idx, "class_label"]
   return(pred.df)
}


get_last_field <- function(x, key) {
   unlist(lapply(strsplit(x, key), function(y) {n=length(y); y[n]}))
}


call_ANN_0 <- function(index.bs, qdat, prev, children, gg) {
   out = cl.clean[colnames(qdat)]
   if (gg == "node") out.nnn = as.character(cl.df.clean[match(out, cl.df.clean$cl), "neighborhood"])
   if (gg %in% neighborhoods) out.nnn = as.character(cl.df.clean[match(out, cl.df.clean$cl), "subclass_label"])
   if (gg %in% subclasses) out.nnn = as.character(cl.df.clean[match(out, cl.df.clean$cl), "cl"])
   names(out.nnn) = colnames(qdat)
   return(out.nnn)
}


build_train_list <- function(
   pre.train.list=NA, 
   query.genes=NA, 
   TrainDir, 
   TaxDir, 
   prefix="", 
   nlevel=4, 
   TaxFN, 
   rm.cl=c(), 
   cl.df.FN="cl.df.rda", 
   cl.means.FN="cl.means.rda", 
   de_parquet.FN="de_parquet", 
   pairs.parquet.FN="pairs.parquet", 
   cl.bin.FN="cl.bin.rda", 
   cl.hierarchy=c('root', 'Level1_label', 'Level2_label', 'cl')) 
{
   tmp = load(file.path(TrainDir, cl.df.FN))
   cl.df = rearrange_cl.df(
      cl.df, 
      cl.hierarchy=cl.hierarchy
   )
   cl.df$cl = as.character(cl.df$cl)
   cl.df$class_label = gsub("/", "_", cl.df$class_label)
   cl.df$subclass_label = gsub("/", "_", cl.df$subclass_label)

   tt21 = table(cl.df$subclass_label, cl.df$class_label)
   tt21.major = colnames(tt21)[apply(tt21, 1, function(x){which.max(x)})]
   names(tt21.major) = rownames(tt21)
   cl.df$class_label = tt21.major[cl.df$subclass_label]

   tmp = load(file.path(TrainDir, cl.means.FN))
   train.cl.dat = cl.means
   colnames(train.cl.dat) = gsub("\\.0$", "", colnames(cl.means))
   common.cluster = intersect(colnames(train.cl.dat), cl.df$cl)
   if (length(rm.cl)>0) {
      common.cluster = setdiff(common.cluster, rm.cl)
   }

   train.cl.dat = train.cl.dat[, common.cluster]
   cl.df = cl.df %>% filter(cl %in% common.cluster)

   if (!is.list(pre.train.list)) {
      print("=====================================")
      print("  marker/index generation begins...  ")
      print("  it will take a day  :)             ")
      print("=====================================")
   }

   # WholeBrain Parquet
   dsFN = file.path(TrainDir, de_parquet.FN)
   pairsFN = file.path(TrainDir, pairs.parquet.FN)
   all.pairs = read_parquet(pairsFN)
   load(file.path(TrainDir, cl.bin.FN))

   select.markers.short = rownames(train.cl.dat)
   if (length(query.genes)==1 && is.na(query.genes)) {
      query.genes = select.markers.short
   }
   if (is.list(pre.train.list)) {
      select.markers = intersect(pre.train.list$all.markers, query.genes)
   } else {
      select.markers = intersect(select.markers.short, query.genes)
   }

   train.cl.dat = train.cl.dat[select.markers, ]

   train.list <-list()
   train.list$cl.dat    = train.cl.dat
   train.list$cl.df     = cl.df
   train.list$nlvl      = nlevel
   train.list$dsFN      = dsFN
   train.list$cl.bin    = cl.bin
   train.list$select.markers = select.markers
   train.list$TaxFN     = TaxFN
   train.list$TaxDir    = TaxDir

   return(train.list)
}


#' Rearrange cl.df to internal format labels
#'
#' This function writes an anndata object in the correct format for all downstream mapping algoriths.
#'
#' @param cl.df (cluster level dataframe)
#' @param cl.hierarchy (column names for cluster levels)
#' @return A copy of the anndata object that is also written to disk
#'
#' @export
rearrange_cl.df <- function (
   cl.df, 
   cl.hierarchy = c('root', 'Level1_label', 'Level2_label', 'cl')
) {
   nlevel=length(cl.hierarchy)
   if (nlevel==2) {
      hier_label = c('root', 'cl')
      cl         = cl.df[, cl.hierarchy[2]]
      cluster_id = cl
      df = data.frame(cl, cluster_id)
   }
   if (nlevel==3) {
      hier_label  = c('root', 'class_label', 'cl')
      class_label = cl.df[, cl.hierarchy[2]]
      cl          = cl.df[, cl.hierarchy[3]]
      cluster_id  = cl
      df = data.frame(cl, cluster_id, subclass_label)
   }
   if (nlevel==4) {
      hier_label = c('root', 'class_label', 'subclass_label', 'cl')
      class_label    = cl.df[, cl.hierarchy[2]]
      subclass_label = cl.df[, cl.hierarchy[3]]
      cl             = cl.df[, cl.hierarchy[4]]
      cluster_id = cl
      df = data.frame(cl, cluster_id, subclass_label, class_label)
   }
   library(dplyr)
   rownames(df) = df$cl

   return(df)
}


correct_index_path <- function(index_FN, qdir) 
{
  MI_FN = file.path(qdir, index_FN) 
  # '/data/HANN-MarkerIndex-Query/SS_nlevel4_marker_index.rda'
  # MI_FN = '/data/HANN-MarkerIndex/nlevel4_marker_index.rda'
  tmp = load(MI_FN)
  for (nn in names(marker_index)) {
    for (ii in 1:100) {
      if (!any(is.na(marker_index[[nn]]$index_tree))) {
        myidx = marker_index[[nn]]$index_tree[[ii]]$index
        
        mi_root = file.path(qdir, basename(dirname(myidx@path)))
        idx_fn = basename(myidx@path)
        newpath = file.path(mi_root, idx_fn)
        
        slot(marker_index[[nn]]$index_tree[[ii]]$index, "path") = newpath
      }
    }
  }
  
  return(marker_index)
}

