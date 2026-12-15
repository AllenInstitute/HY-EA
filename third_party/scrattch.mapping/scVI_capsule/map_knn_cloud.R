# Modified from scrattch.mapping (kNN helpers of R/HANN_utils.R, commit d722c0c), (c) Allen Institute, licensed under GPL-3.
# Changed for the HY-EA analyses (Kim et al.), 2023-2026. See third_party/README.md and third_party/LICENSE.
library(Matrix)
library(dplyr)
library(scrattch.hicat)
library(scrattch.bigcat)

# library(matrixStats)
# library(BiocNeighbors)
# require(doMC)
# require(foreach)


#' Get L2 normalization
#'
#' @param X (Input matrix)
#' @param by="column" (Axis for normalization)
#'
#' @return X (Normalized input matrix)
#'
#' @examples
l2norm <- function(X, by="column")
{
  if (by=="column") {
    l2norm <- sqrt(Matrix::colSums(X^2))
    if (!any(l2norm==0)) {
      X=sweep(X, 2, l2norm, "/", check.margin=FALSE)
    }
    else{
      warning("L2 norms of zero detected for distance='Cosine, no transformation")
    }
  } else {
    l2norm <- sqrt(Matrix::rowSums(X^2))
    if (!any(l2norm==0)) {      
      X = X / l2norm
    }
    else{
      warning("L2 norms of zero detected for distance='Cosine'")
      X = X / pmax(l2norm,1)
    }
  }
}


#' Get KNN
#'
#' @param dat (Ngene X Ncell)
#' @param ref.dat (Ngene X Ncell)
#' @param k (Number of neighbors)
#' @param method (Method used for KNN)
#' @param dim=NULL (NOT USED!)
#' @param index=NULL (KNN index)
#' @param build.index=FALSE (Build new index if FALSE)
#' @param transposed=TRUE (Expects genes x cells by default)
#' @param return.distance=FALSE (Toggles output format)
#'
#' @return knn.index if return.distance=FALSE else list(knn.index, distance=knn.distance)
#' @export
#'
#' @examples
get_knn <- function(dat, ref.dat, k, method ="cor", dim=NULL, index=NULL, build.index=FALSE, transposed=TRUE, return.distance=FALSE)
  {
    # Load query data and meetadata
    if(transposed){
      cell.id = colnames(dat)
    }
    else{
      cell.id = row.names(dat)
    }    
    if(transposed){
      if(is.null(index)){
        ref.dat = Matrix::t(ref.dat)
      }
      dat = Matrix::t(dat)
    }

    # Select KNN method
    if(method=="RANN"){
      library(RANN)
      knn.result = RANN::nn2(ref.dat, dat, k=k)
    }
    else if(method %in% c("Annoy.Euclidean", "Annoy.Cosine", "cor")){
      library(BiocNeighbors)
      # Build new index
      if(is.null(index)){
        # Normalize reference data
        if(method=="cor"){
          ref.dat = ref.dat - rowMeans(ref.dat)
          ref.dat = l2norm(ref.dat, by="row")
        }
        else if (method=="Annoy.Cosine"){
          ref.dat = l2norm(ref.dat, by="row")
        }

        # Build new index
        if(build.index){
          index = buildAnnoy(ref.dat)
        }
      }

      # Normalize query data
      if (method=="Annoy.Cosine"){
        dat = l2norm(dat, by="row")
      }
      else if (method=="cor"){
        dat = dat - rowMeans(dat)
        dat = l2norm(dat, by="row")
      }

      # Query for KNN
      knn.result = queryAnnoy(X=ref.dat, query=dat, k=k, precomputed=index)
    }
    else{
      stop(paste(method, "method unknown"))
    }

    # Extract index and distances
    knn.index = knn.result[[1]]
    knn.distance = knn.result[[2]]
    row.names(knn.index) = row.names(knn.distance) = cell.id

    # Toggle output
    if(!return.distance){
      return(knn.index)
    }
    else{
      list(index=knn.index, distance=knn.distance)
    }
  }


#' Get KNN
#'
#' @param dat (Ngene X Ncell)
#' @param ref.dat (Ngene X Ncell)
#' @param k=1 (Number of neighbors)
#' @param method (Method for KNN)
#' @param dim=NULL (NOT USED!)
#' @param index=NULL (KNN index)
#' @param build.index=FALSE (Build new index if FALSE)
#' @param transposed=TRUE (Expects genes x cells by default)
#' @param batch.size (Number of cells to use in each batch)
#' @param mc.cores=1 (Number of cores to use in parallel)
#' @param return.distance=FALSE (Toggles output format) 
#'
#' @return knn.index if return.distance=FALSE else list(knn.index, distance=knn.distance)
#' @export
#'
#' @examples
get_knn_batch <- function(dat, ref.dat, k=1, method="cor", dim=NULL, index=NULL, build.index=FALSE, transposed=TRUE, batch.size, mc.cores=1, return.distance=FALSE, ...)
  {
    # Toggle output format by selecting how to combine batches
    if(return.distance){
      combine_fun = "knn_combine"
    }
    else{
      combine_fun = "rbind"
    }

    # Define curried function
    #' @param bin (sequence of column (cell) indices to use for each batch, obtained from split)
    get_knn_wrapper <- function(bin){
      get_knn(dat=dat[row.names(ref.dat), bin, drop=FALSE], ref.dat=ref.dat, k=k, method=method, dim=dim, index=index, build.index=build.index, transposed=transposed, return.distance=return.distance, ...)
    }

    # Retrieve batch results
    results <- batch_process(x=1:ncol(dat), batch.size=batch.size, mc.cores=mc.cores, .combine=combine_fun, FUN=get_knn_wrapper)
    return(results)
  }


#' Combine KNN results
#'
#' @param result.1 (Output 1 from KNN)
#' @param result.2 (Output 2 from KNN)
#' @return list(knn.index, knn.distance)
knn_combine <- function(result.1, result.2)
{
  knn.index = rbind(result.1[[1]], result.2[[1]])
  knn.distance = rbind(result.1[[2]], result.2[[2]])
  return(list(knn.index, knn.distance))
}


#' Batch process
#'
#' @param x (Sequence from 1:ncol(query data))
#' @param batch.size (Number of cells in each batch)
#' @param FUN (Wrapper for batch knn to curry query data)
#' @param mc.cores (Number of cores)
#' @param .combine (Use `rbind` for just index, `knn_combine` to also return distances)
#' @param ... 
#'
#' @return results for get_knn_batch(params)
#' @export
#'
#' @examples
batch_process <- function(x, batch.size, FUN, mc.cores=1, .combine="c", ...)
  {
    require(foreach)
    require(doMC)

    # Set number of cores
    if (mc.cores == 1) {
      registerDoSEQ()
    }
    else {
      registerDoMC(cores=mc.cores)
      # on.exit(parallel::stopCluster(), add = TRUE)
    }

    # Retrieve indices to use for each batch
    bins = split(x, floor((1:length(x)) / batch.size))

    # Retrieve and join batch results
    results = foreach(i=1:length(bins), .combine=.combine) %dopar% FUN(bins[[i]], ...)
    return(results)
  }


#' Build train index
#'
#' @param cl.dat (Reference cluster list)
#' @param method (Vector of method names)
#' @param fn (File name for temp file)
#'
#' @return train index
#' @export
#'
#' @examples
build_train_index <- function(cl.dat, method=c("Annoy.Cosine", "cor", "Annoy.Euclidean"),fn=tempfile(fileext=".idx"))
  {
    # Load method and reference
    library(BiocNeighbors)
    method = method[1]
    ref.dat = Matrix::t(cl.dat)

    # Normalize reference data
    if(method=="cor"){
      ref.dat = ref.dat - rowMeans(ref.dat)
      ref.dat = l2norm(ref.dat,by = "row")
    }
    else if (method=="Annoy.Cosine"){
      ref.dat = l2norm(ref.dat,by = "row")
    }

    # Build index
    index = buildAnnoy(ref.dat, fname=fn)
    return(index)    
  }


build_train_index_bs <- function(cl.dat, method= c("Annoy.Cosine", "cor", "Annoy.Euclidean"),sample.markers.prop=0.8, iter=100, mc.cores=10,fn=tempfile(fileext=".idx"), parallel.train.dat=FALSE)
  {
    library(BiocNeighbors)
    require(doMC)
    require(foreach)
    registerDoMC(cores=mc.cores)

    if (is.na(sample.markers.prop)) {
       index = build_train_index(cl.dat = cl.dat, method=method, fn=paste0(fn, ".",1))
       return(list(list(cl.dat=cl.dat, index=index)))
    } else {
      # For each cluster, find markers that discriminate it from other types
      if (parallel.train.dat) {
        train.dat <- foreach(i=1:iter, .combine="c") %dopar% {
          train.markers = sample(row.names(cl.dat), round(nrow(cl.dat) * sample.markers.prop))
          train.cl.dat = cl.dat[train.markers,]
          index = build_train_index(cl.dat = train.cl.dat, method=method, fn = paste0(fn, ".",i))
          return(list(list(cl.dat=train.cl.dat, index=index)))
        }
      } else {
        train.dat = list()
        for (i in 1:iter) {
          train.markers = sample(row.names(cl.dat), round(nrow(cl.dat) * sample.markers.prop))
          train.cl.dat = cl.dat[train.markers,]
          index = build_train_index(cl.dat = train.cl.dat, method=method, fn = paste0(fn, ".",i))
          train.dat[[i]] = list(list(cl.dat=train.cl.dat, index=index))
        }
      }
    }
  }


map_cells_knn <- function(topk=1,test.dat, cl.dat, train.index=NULL, method = c("Annoy.Cosine","cor"), batch.size=5000, mc.cores=1)
  {

    cl.knn = get_knn_batch(test.dat, cl.dat, k=topk, index=train.index, method=method, transposed=TRUE, batch.size=batch.size, mc.cores=mc.cores,return.distance=TRUE)
    knn.index = cl.knn[[1]]
    knn.dist = cl.knn[[2]]
    map.df = data.frame(sample_id=colnames(test.dat), cl = colnames(cl.dat)[knn.index], dist = knn.dist)
    return(map.df)
  }


map_cells_knn_bs <- function(topk=1, test.dat, iter=100,cl.dat=NULL,train.index.bs=NULL, method = c("Annoy.Cosine","cor"), mc.cores=20, ...)
  {
    require(doMC)
    require(foreach)
    mc.cores = min(mc.cores, length(train.index.bs))
    registerDoMC(cores=mc.cores)
    ###for each cluster, find markers that discriminate it from other types
    if(!is.null(train.index.bs)){
      iter = length(train.index.bs)
    } else{
      idx = match(rownames(cl.dat), rownames(test.dat))
      if (any(is.na(idx))) {
         print("some genes in the train data set are missing from query data")
         common.gene = intersect(rownames(cl.dat), rownames(test.dat))
         cl.dat = cl.dat[common.gene,]
      }
      train.index.bs = build_train_index_bs(cl.dat, method=method,iter=iter, ...)
    }
    library(data.table)
    map.list <- foreach(i=1:iter, .combine="c") %dopar% {
      train.index = train.index.bs[[i]]$index
      cl.dat = train.index.bs[[i]]$cl.dat
      map.df=map_cells_knn(topk, test.dat, cl.dat, train.index, method = c("Annoy.Cosine","cor"))
      map.df = list(map.df)
    }
    map.df = rbindlist(map.list)
    map.df = map.df %>% group_by(sample_id, cl) %>% summarize(freq=n(),dist = mean(dist))
    map.df$freq = map.df$freq/iter
    best.map.df = map.df %>% group_by(sample_id) %>% summarize(best.cl= cl[which.max(freq)],prob=max(freq), avg.dist = dist[which.max(freq)])
    if(method=="cor"){
      best.map.df = best.map.df%>% mutate(avg.cor = 1 - avg.dist^2/2)
    }
    return(list(map.freq=map.df, best.map.df = best.map.df))    
  }


# cl.list is cluster membership at different levels, finest at the beginning.
# val is a vector associated with sample_id
# compute z_score aggregate at different levels of clustering, start with finest level of clustering, and resort to higher level if not enough sample size
z_score <- function(cl.list, val, min.samples =100)
  {

    sample_id = names(cl.list[[1]])
    z.score = c()
    for(i in 1:length(cl.list)){
      cl=cl.list[[i]][sample_id]
      cl.size = table(cl)
      if(i !=length(cl.list)){
        select.cl = names(cl.size)[cl.size > min.samples]
      }
      else{
        select.cl = names(cl.size)
      }
      df = data.frame(sample_id = names(cl),cl=cl, val=val[names(cl)])      
      df = df %>% filter(cl %in% select.cl) %>% group_by(cl) %>% mutate(z = (val - mean(val))/sd(val))
      z.score[df$sample_id] = df$z
      sample_id = setdiff(sample_id, df$sample_id)      
    }
    return(z.score)
  }
