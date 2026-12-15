# Modified from scrattch.bigcat (R/markers.parquet.R), (c) Allen Institute, licensed under GPL-3.
# Changed for the HY-EA analyses (Kim et al.), 2023-2026. See third_party/README.md and third_party/LICENSE.
get_gene_score_ds <- function(ds, to.add, genes, cl.bin, de=NULL, max.num=1000, mc.cores=20)
{
  require(doMC)
  registerDoMC(cores=mc.cores)
  if(!is.null(de)){
    tmp.de = suppressMessages(de %>% right_join(to.add[,c("P1","P2")]))
    gene.score = tmp.de %>% group_by(gene) %>% summarize(score = sum(as.numeric(max.num- rank))) %>% filter(gene %in% genes) %>% arrange(-score)   
  }
  else{
    to.add = suppressMessages(to.add %>% left_join(cl.bin,by=c("P1"="cl")) %>% left_join(cl.bin,by=c("P2"="cl")))
    cl.bin.x = to.add %>% pull(bin.x) %>% unique
    cl.bin.y = to.add %>% pull(bin.y) %>% unique  
    tmp = foreach::foreach(bin1=cl.bin.x,.combine="c")%:%
      foreach::foreach(bin2=cl.bin.y, .combine="c")%dopar% {
        cat(bin1, bin2, '\r')
        tmp.pairs = to.add %>%  filter(bin.x == bin1 & bin.y ==bin2)
        tmp.de = ds %>% filter(bin.x == bin1 & bin.y ==bin2 & gene %in% genes & rank < max.num & P1 %in% tmp.pairs$P1 & P2 %in% tmp.pairs$P2) %>% collect
        tmp.de = suppressMessages(tmp.de %>% right_join(tmp.pairs,by=c("P1","P2")))
        gene.score = tmp.de %>% group_by(gene) %>% summarize(rank.sum = sum(max.num- rank))
        list(gene.score)
      }
    gene.score=rbindlist(tmp)
    gene.score = gene.score %>% group_by(gene) %>% summarize(score=sum(as.numeric(rank.sum))) %>% arrange(-score)
  }
  return(gene.score)
}


update_gene_score_ds <- function(gene.score, ds, to.remove, cl.bin, de=NULL, max.num=1000, mc.cores=20)
{
  require(doMC)
  registerDoMC(cores=mc.cores)
  to.remove = suppressMessages(to.remove %>% left_join(cl.bin,by=c("P1"="cl")) %>% left_join(cl.bin,by=c("P2"="cl")))
  cl.x = to.remove %>% pull(P1) %>%unique
  cl.y = to.remove %>% pull(P2) %>%unique
  
  cl.bin.x = to.remove %>% pull(bin.x) %>% unique
  cl.bin.y = to.remove %>% pull(bin.y) %>% unique
  if(!is.null(de)){
    tmp.de = suppressMessages(de %>% right_join(to.remove))
    rm.gene.score = tmp.de %>% group_by(gene) %>% summarize(rm.score = sum(max.num- rank))
  }
  else{
    if(length(cl.bin.x)*length(cl.bin.y) * nrow(gene.score) < 10^6){
      de=  ds %>% filter(bin.x %in% cl.bin.x & bin.y %in% cl.bin.y & gene %in% gene.score$gene & rank < max.num & P1 %in% cl.x & P2 %in% cl.y) %>% collect
      tmp.de = suppressMessages(de %>% right_join(to.remove))
      rm.gene.score = tmp.de %>% group_by(gene) %>% summarize(rm.score = sum(max.num- rank))        
    }
    else{
      tmp=foreach::foreach(bin1=cl.bin.x,.combine="c")%:%
        foreach::foreach(bin2=cl.bin.y,.combine="c")%dopar% {
          tmp.pairs = to.remove %>%  filter(bin.x == bin1 & bin.y ==bin2)
          tmp.de = ds %>% filter(bin.x == bin1 & bin.y ==bin2 & gene %in% gene.score$gene & rank < max.num & P1 %in% tmp.pairs$P1 & P2 %in% tmp.pairs$P2) %>% collect
          tmp.de = suppressMessages(tmp.de %>% right_join(tmp.pairs))
          gene.score = tmp.de %>% group_by(gene) %>% summarize(rank.sum = sum(max.num- rank))
          list(gene.score)
        }
      rm.gene.score=rbindlist(tmp)      
      if(is.null(rm.gene.score)|nrow(rm.gene.score)==0){
        return(gene.score)
      }
      rm.gene.score = rm.gene.score %>% group_by(gene) %>% summarize(rm.score=sum(as.numeric(rank.sum)))
    }
  }
  tmp = suppressMessages(gene.score %>% left_join(rm.gene.score) %>% mutate(rm.score = ifelse(is.na(rm.score), 0, rm.score)) %>% mutate(new.score = score - rm.score))
  tmp = tmp%>% select(gene, new.score) %>% rename(score=new.score) %>% filter(score > 0) %>% arrange(-score)
  return(tmp)
}


check_pairs_ds <- function(de.dir, to.add, genes,cl.bin, de=NULL, mc.cores=10, max.num=1000)
{
  require(doMC)
  registerDoMC(cores=mc.cores)
  to.add = to.add[,c("P1","P2")]
  to.add = suppressMessages(to.add %>% left_join(cl.bin,by=c("P1"="cl")) %>% left_join(cl.bin,by=c("P2"="cl")))
  select.P1 = to.add %>% pull(P1) %>% unique
  select.P2 = to.add %>% pull(P2) %>% unique    
  if(!is.null(de)){
    de.checked = suppressMessages(to.add %>% left_join(de %>% filter(rank < max.num & gene %in% genes)) %>% group_by(P1,P2) %>% summarize(checked=sum(!is.na(gene))))
  }
  else{
    cl.bin.x = to.add %>% pull(bin.x) %>% unique
    cl.bin.y = to.add %>% pull(bin.y) %>% unique
    if(length(cl.bin.x)*length(cl.bin.y)*length(genes) < 10^5){
      ds = open_dataset(de.dir)
      de = ds %>% filter(bin.x  %in% cl.bin.x & bin.y %in% cl.bin.y & gene %in% genes & P1 %in% select.P1 & P2 %in% select.P2 & rank < max.num ) %>% collect
      de.checked = suppressMessages(to.add %>% left_join(de %>% filter(rank < max.num & gene %in% genes)) %>% group_by(P1,P2) %>% summarize(checked=sum(!is.na(gene))))
    }
    else{
      log.dir <- file.path('/scratch/log')
      dir.create(log.dir, showWarnings = FALSE, recursive = TRUE)
      
      de.checked=foreach::foreach(bin1=cl.bin.x,.combine="c")%:%
        foreach::foreach(bin2=cl.bin.y,.combine="c")%dopar% {

          log.file <- file.path(log.dir, paste0('dopar.binx=', bin1, '.biny=', bin2, '.log'))

          cat(paste0('starting %dopar% task for bin.x=', bin1, ' bin.y=', bin2), file=log.file)
          cat(paste0('de.dir: ', de.dir), file=log.file, append=TRUE)
          cat(paste0('bin: ', bin1, ', ', bin2), file=log.file, append=TRUE)
          
          tmp.pairs = to.add %>%  filter(bin.x == bin1 & bin.y ==bin2)
          ###
          #tmp.de =ds %>% filter(bin.x == bin1 & bin.y ==bin.y) %>% collect %>% filter(gene %in% genes & rank < max.num)
          #Directly read from parquet file is faster
          d = file.path(de.dir, paste0("bin.x=",bin1), paste0("bin.y=",bin2))
          fn = file.path(d, dir(d, pattern="parquet"))
          
          cat(paste0('fn: ', fn), file=log.file, append=TRUE)

          tmp.de = read_parquet(fn)
          tmp.de = tmp.de %>% filter(gene %in% genes & rank < max.num)
          tmp.de = suppressMessages(tmp.de %>% right_join(tmp.pairs))
          de.checked = suppressMessages(tmp.de %>% group_by(P1,P2) %>% summarize(checked=n()))

          cat('finished', file=log.file, append=TRUE)

          list(de.checked)
        }      
      de.checked = rbindlist(de.checked)
    }
  }
  return(de.checked)
}


#' Select marker genes from dataset
#'
#' @param de.dir (Dataset file name)
#' @param cl.bin (bin used for DE(???))
#' @param select.cl=NULL (Cluster names)
#' @param top.n=15 (Top genes to use for marker gene comparison)
#' @param mc.cores=10 (Number of cores to use for parallelization)
#'
#' @return marker genes
#' @export
#'
#' @examples
select_markers_ds <- function(de.dir, cl.bin, select.cl=NULL, top.n=20, mc.cores=10)
{
  # Load dataset
  ds = open_dataset(de.dir)

  # Subset dataframe to target clusters
  if(!is.null(select.cl)){
    cl.bin = cl.bin %>% filter(cl %in% select.cl)
  }

  # Retrieve selected cluster names (???)
  select.bin = cl.bin %>% pull(bin) %>% unique

  # Set number of cores to use in parallel
  mc.cores=min(mc.cores, length(select.bin))
  library(parallel)    
  require(doMC)
  require(foreach)
  registerDoMC(cores=mc.cores)

  # Retrieve top genes (???) from each pair of clusters
  tmp=foreach::foreach(bin1=select.bin, .combine="c")%:%
    foreach::foreach(bin2=select.bin, .combine="c")%dopar% {
      # Retrieve something (???)
      de = ds %>% filter(bin.x %in% bin1 & bin.y %in% bin2)

      # Filter clusters or something (???)
      if(is.null(select.cl)){
        de = de %>% filter(P1 %in% select.cl & P2 %in% select.cl)            
      }

      # Retrieve unique top genes
      de %>% filter(rank <= top.n) %>% pull(gene) %>% unique
    }
  select.markers=unique(tmp)
  return(select.markers)
}


##' .. content for \description{} (no empty lines) ..
##'
##' .. content for \details{} ..
##' @title 
##' @param ds 
##' @param add.num 
##' @param genes.allowed 
##' @param de 
##' @param max.num 
##' @param cl.means 
##' @param all.pairs 
##' @param mc.cores 
##' @return 
##' @author Zizhen Yao
select_markers_pair_direction_ds <- function(de.dir, add.num, genes, cl.bin, de=NULL, mc.cores=20, max.genes=1000, byg=10, ...)
{
  ds = open_dataset(de.dir)
  select.genes=c()
  if(!is.null(de)){
    de = de %>% filter(gene %in% genes)
  }
  add.num = suppressMessages(add.num %>% left_join(cl.bin,by=c("P1"="cl")) %>% left_join(cl.bin,by=c("P2"="cl")))
  gene.score= get_gene_score_ds(ds, to.add=add.num, genes=genes,cl.bin=cl.bin, de=de, mc.cores=mc.cores, ...)
  print(dim(gene.score))
  while(nrow(add.num)>0 & length(genes)>0 & length(select.genes)< max.genes){      
    if(is.null(gene.score) | nrow(gene.score)==0){
      break
    }
    if (length(gene.score$gene)> byg) g = as.character(gene.score$gene[1:byg])
    else g = as.character(gene.score$gene)

    new.checked = check_pairs_ds(de.dir, to.add=add.num %>% select(P1,P2), genes=g,cl.bin=cl.bin,de=de, mc.cores=mc.cores, ...)
    add.num$checked=NULL
    add.num = suppressMessages(add.num %>% left_join(new.checked, by=c("P1","P2")))      
    add.num = add.num %>% mutate(checked=ifelse(is.na(checked),0,checked)) %>% mutate(num = num-checked)
    to.remove = add.num %>% filter(num <=0) %>% select(P1,P2)
    add.num = add.num %>% filter(num > 0)
    genes = setdiff(genes,g)
    select.genes=c(select.genes,g)
    cat('gene_score', dim(gene.score), length(select.genes), '\r')
    gene.score = update_gene_score_ds(gene.score, ds, to.remove, cl.bin, de=de, mc.cores=mc.cores, ...)
    gene.score = gene.score %>% filter(gene %in% genes)
    if(!is.null(de)){
      de = de %>% filter(!(gene %in% g))
      if(is.null(de)| nrow(de)==0){
        break
      }
    }
  }
  return(list(select.genes=select.genes, de=de))
}


#' Retrieves list of up.genes, down.genes, to.add
#'
#' @param g1 (Cluster names for group 1)
#' @param g2 (Cluster names for group 1)
#' @param ds (Dataset)
#' @param genes (Marker genes to use)
#' @param cl.bin (???)
#' @param select.sign="up" (E.g. c("up", "down"))
#' @param n.markers=20 (Top genes to use for marker gene comparison)
#' @param mc.cores=1 (Number of cores to use for parallelization)
#'
#' @return list(up.genes, down.genes, to.add)
#' @export
#'
#' @examples
# Always directory
select_markers_pair_group_top_ds <- function(g1, g2, ds, genes, cl.bin, select.sign="up", n.markers=20, mc.cores=1, ...)
{
  require(matrixStats)
  require(data.table)
  require(arrow)
  require(dplyr)

  require(doMC)
  registerDoMC(cores=mc.cores)
  up.to.add = down.to.add = NULL
  up.genes = down.genes = NULL

  # Retrieve up genes
  if("up" %in% select.sign){
    up.to.add = as.data.frame(create_pairs(g1, g2, direction="unidirectional"))
    up.gene.score = get_gene_score_ds(ds, to.add=up.to.add, genes=genes, cl.bin=cl.bin, mc.cores=mc.cores, ...)
    up.genes = head(up.gene.score$gene, n.markers)
  }

  # Retrieve down genes
  if("down" %in% select.sign){
    down.to.add = as.data.frame(create_pairs(g2, g1,direction="unidirectional"))
    down.gene.score  = get_gene_score_ds(ds, to.add=down.to.add, genes=genes, cl.bin=cl.bin, mc.cores=mc.cores, ...)
    down.genes = head(down.gene.score$gene, n.markers)
  }

  # Combine and return list of results
  to.add=rbind(up.to.add, down.to.add)
  return(list(up.genes=up.genes, down.genes=down.genes, to.add=to.add))
}


#
#' Select marker genes by groups from dataset
#'
#' @param de.dir (List of train reference elements)
#' @param cl.group (Dataframe with columns "cl" and "group")
#' @param genes (Marker genes to use)
#' @param cl.bin (bin used for DE(???))
#' @param select.groups=unique(cl.group$group) (Group names)
#' @param n.markers=20 (Top genes to use for marker gene comparison) (n.top.genes)
#' @param mc.cores=1 (Number of cores to use for parallelization)
#' @param byg=10 (???)
#'
#' @return marker genes
#' @export
#'
#' @examples
select_markers_groups <- function(
  de.dir, 
  cl.group, 
  genes, 
  cl.bin, 
  select.groups=unique(cl.group$group), 
  n.markers=20, 
  mc.cores=1, 
  byg=10, 
  parallel.group.markers=FALSE, 
  ...
) {
  # Load dataset
  ds = open_dataset(de.dir)
  cl.group$cl = as.character(cl.group$cl)
  group_pair=create_pairs(unique(cl.group$group))
  library(parallel)
  require(doMC)
  require(foreach)
  registerDoMC(cores=mc.cores)

  # Combine markers after retrieving from each pair of groups
  if (parallel.group.markers) {
    group.markers <- foreach(i=1:nrow(group_pair), .combine="c") %dopar% {
      x= group_pair[i,1]
      y= group_pair[i,2]
      cat(i, nrow(group_pair), x, ' vs ', y, "\n")

      # Retrieve cluster names for each group
      g1 = cl.group %>% filter(group==x) %>% pull(cl)
      g2 = cl.group %>% filter(group==y) %>% pull(cl)

      # Retrieve markers using clusters for each group in pair
      result = select_markers_pair_group_top_ds(g1, g2, ds=ds, n.markers=n.markers, genes=genes,cl.bin=cl.bin, select.sign=c("up", "down"), ...)
      list(c(result$up.genes, result$down.genes))
    }
  } else {
    group.markers = list()
    for (i in 1:nrow(group_pair)) {
      x= group_pair[i,1]
      y= group_pair[i,2]
      cat(i, nrow(group_pair), x, ' vs ', y, "\n")

      # Retrieve cluster names for each group
      g1 = cl.group %>% filter(group==x) %>% pull(cl)
      g2 = cl.group %>% filter(group==y) %>% pull(cl)

      # Retrieve markers using clusters for each group in pair
      result = select_markers_pair_group_top_ds(
        g1, 
        g2, 
        ds=ds, 
        n.markers=n.markers, 
        genes=genes, 
        cl.bin=cl.bin, 
        select.sign=c("up", "down"), 
        mc.cores=mc.cores, 
        ...
      )
      group.markers[[i]] = list(c(result$up.genes, result$down.genes))
    }
  }

  # Retrieve unique markers from groups
  group.markers = unique(unlist(group.markers))  

  # Retrieve pairs between clusters
  pairs = as.data.frame(create_pairs(cl.group$cl, direction="directional"))
  pairs$pair = row.names(pairs)
  pairs = suppressMessages(pairs %>% left_join(cl.group, by=c("P1"="cl")))
  pairs = suppressMessages(pairs %>% left_join(cl.group, by=c("P2"="cl")))
  pairs = pairs %>% filter(group.x!=group.y) 
  
  # Check number of marker genes to add (???)
  registerDoMC(cores=mc.cores)
  de.checked.num = check_pairs_ds(de.dir, pairs[, c("P1", "P2")], genes=group.markers, cl.bin=cl.bin, mc.cores=mc.cores, ...)
  add.num = suppressMessages(pairs %>% left_join(de.checked.num) %>% mutate(num=n.markers - checked))
  
  # Remove selected marker genes from background of genes to consider for further genes
  select.markers = group.markers
  genes = setdiff(genes, select.markers)

  # Retrieve additional markers to meet target number of genes
  more.markers <- select_markers_pair_direction_ds(de.dir, add.num=add.num,  genes=genes, cl.bin=cl.bin, mc.cores=mc.cores, byg=byg, ...)
  select.markers = c(select.markers, more.markers$select.genes)
  return(select.markers)
}

