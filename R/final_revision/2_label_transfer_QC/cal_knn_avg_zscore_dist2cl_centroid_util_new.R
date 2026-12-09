
# Follows cal_knn_avg_zscore_dist_global in distance_qc.py: distance of each cell to its label centroid
# (raw.dist = dist2ref), KNN-distance-weighted average of that distance over each cell's neighbors
# (avg.dist2ref), then z-score of the average within zlabel, clipped at +/- zthr (zscore.avg.dist2ref).
cal_knn_avg_zscore_dist <- function(
   rd.dat,                # latent space (cells x dims, rownames = sample_id)
   cl,                    # mapped label (named by sample_id)
   label_cl.df,           # cl.df column for mapped label
   cl.df,                 # cluster level taxonomy data.frame (AIT21 or WMB consensus ...)
   knn.index=NULL,        # n x k row numbers of rd.dat, self excluded (build_hnsw_knn(rd.dat)$index);
                          #   NULL = compute with build_hnsw_knn(rd.dat, K)
   knn.distance=NULL,     # n x k distances matching knn.index (build_hnsw_knn(rd.dat)$distance)
   dist_method="cor",     # distance metric ('cor' or 'Euclidean')
   zlabel="subclass",     # mean/sd estimate level .. one of the columns in data.frame cl.df
   cl.centroid=NULL,      # optional centroids (rows = labels in cl, cols = rd.dat dims), e.g. reference
                          #   cluster centroids; NULL = median of the cells in rd.dat for each label
   K=15,                  # number of neighbors when knn.index is NULL
   sd.thr=NA,             # zlabel groups with sd below sd.thr use the sd of all cells
   zthr=3.5               # z-scores are clipped at +/- zthr (NA = no clipping)
)
{
if (0) {
   label_cl.df='subclass'   # cl.df column for mapped label
   cl.df=cl.df.v4         # cluster level taxonomy data.frame (AIT21 or WMB consensus ...)
   knn.index=NULL        # knn.index among samples in rd.dat
   dist_method="cor"     # distance metric ('cor' or 'Euclidean')
   zlabel="subclass"
}

   if (is.factor(cl)) {tmp = names(cl) ; cl = as.character(cl) ; names(cl) = tmp }
   if (is.null(names(cl))) stop("cl must be named by sample_id")
   if (!all(names(cl) %in% rownames(rd.dat))) stop("some names(cl) are not rownames of rd.dat")
   cl.label.df = as.data.frame(cl.df)[, c(label_cl.df, zlabel)] %>% unique()   # tibble/data.table -> data.frame
   colnames(cl.label.df) = c("cl", zlabel)

   print("# calculating... distance to cluster centroid")
   RFmapped_cl.dist = cal_dist2cl_centroid(rd.dat, cl, dist_method, cl.centroid=cl.centroid)
   my_dist = RFmapped_cl.dist[match(rownames(rd.dat), RFmapped_cl.dist$sample_id), "my_dist"]
   names(my_dist) = rownames(rd.dat)

   if (is.null(knn.index)) {
      print("# calculating KNN using HNSW (approximate search)")
      knn = build_hnsw_knn(rd.dat, k=K)
      knn.index = knn$index ; knn.distance = knn$distance
   }

   print("# calculating knn weighted average of raw distances (avg.dist2ref)")
   avg_dist = knn_average(my_dist, knn.index, knn.distance)

   print("# calculating zscore of knn-averaged distances (zscore.avg.dist2ref)")
   zscore_avg = zscore_within_label(cl, avg_dist, cl.label.df, sd.thr=sd.thr, my_label=zlabel, zthr=zthr)[[zlabel]]

   out = data.frame(sample_id=rownames(rd.dat), cl=unname(cl[rownames(rd.dat)]), raw.dist=my_dist, dist2ref=my_dist,
                    avg.dist2ref=avg_dist, zscore.avg.dist2ref=unname(zscore_avg[rownames(rd.dat)]))
   return(out)
}



# Distance of each cell to the centroid of its label: (1 - Pearson cor)/2 or Euclidean.
# Centroids are the per-label median of rd.dat, or the rows of cl.centroid when given.
cal_dist2cl_centroid <- function(rd.dat, cl, my_methods=c("Euclidean", "cor"), cl.centroid=NULL)
{
   require(foreach)
   require(doMC)
   registerDoMC(25)

   labels = unique(as.character(cl))
   if (!is.null(cl.centroid)) {
      missing = setdiff(labels, rownames(cl.centroid))
      if (length(missing) > 0) stop("cl.centroid has no row for labels: ", paste(head(missing, 10), collapse=", "))
      if (ncol(cl.centroid) != ncol(rd.dat)) stop("cl.centroid and rd.dat have different numbers of dimensions")
   }

   mmm = my_methods[1]
   if (mmm %in% c('euc', 'Euclidean')) {
      dist_to <- function(x, ctr) sqrt(rowSums(sweep(x, 2, ctr)^2))
   } else if (mmm %in% c('cor', 'Correlation')) {
      dist_to <- function(x, ctr) {         # (1 - cor(cell, centroid))/2 for every cell at once
         xc = x - rowMeans(x)
         cc = ctr - mean(ctr)
         r = as.vector(xc %*% cc) / (sqrt(rowSums(xc^2)) * sqrt(sum(cc^2)))
         (1 - r)/2
      }
   } else {
      stop("unknown dist_method: ", mmm)
   }

   label_order <- foreach (i=1:length(labels), .combine='rbind') %dopar% {
      i.label = labels[i]
      i.sample = names(cl)[as.character(cl)==i.label]
      i.common = intersect(i.sample, rownames(rd.dat))
      i.rd = rd.dat[match(i.common,rownames(rd.dat)), , drop=FALSE]
      i.centroid = if (is.null(cl.centroid)) apply(i.rd, 2, median) else as.numeric(cl.centroid[i.label, ])
      data.frame(sample_id=i.common, my_dist=dist_to(i.rd, i.centroid))
   }
   return(label_order)
}

zscore_within_label <- function(cl, my_dist,cl.df,sd.thr=NA, my_label, zthr=NA)
{
   require(foreach)
   require(doMC)
   registerDoMC(25)
   cl.df = as.data.frame(cl.df)   # a tibble here returns 1-column tibbles below and only single-cluster groups get z-scores
   out = list()
   for (lll in my_label) {
      labels = unique(as.character(as.matrix(cl.df[match(unique(cl), cl.df$cl), lll])))
      all.sd = sd(my_dist[names(cl)], na.rm=TRUE)

      #mean / sd
      cluster_dist_zscore_label <- foreach(i=1:length(labels), .combine='rbind') %dopar% {
         lbl = labels[i]
         cat(paste(i, ' out of ', length(labels),  ' : ', lbl), '\r')
         cluster.df = cl.df[cl.df[, lll] == lbl, 'cl']
         if (length(cluster.df)>0) {
            lbl.sample_id = names(cl)[cl %in% cluster.df]
            lbl.cluster_dist = my_dist[lbl.sample_id]

            lbl.mean = mean(lbl.cluster_dist, na.rm=T)
            lbl.sd = sd(lbl.cluster_dist, na.rm=T)
            if (!is.na(sd.thr) && !is.na(lbl.sd) && lbl.sd < sd.thr) lbl.sd=all.sd
            if (is.na(lbl.sd) || lbl.sd==0.0) {
               lbl.cluster_dist.zscore_lbl = rep(0.0, length(lbl.sample_id))
            } else {
               lbl.cluster_dist.zscore_lbl =(lbl.cluster_dist-lbl.mean)/lbl.sd
               if (!is.na(zthr)) lbl.cluster_dist.zscore_lbl = pmin(pmax(lbl.cluster_dist.zscore_lbl, -zthr), zthr)
            }
            lbl.cluster_dist.zscore_lbl.df = data.frame(sample_id=lbl.sample_id,
                                                         zscore=lbl.cluster_dist.zscore_lbl)
         } else {
            lbl.cluster_dist.zscore_lbl.df = c()
         }
         lbl.cluster_dist.zscore_lbl.df
      }
      zzz = cluster_dist_zscore_label$zscore
      names(zzz) = cluster_dist_zscore_label$sample_id
      out[[lll]] = zzz
   }
   return(out)
}



# Approximate KNN via HNSW (port of _build_hnsw_knn in distance_qc.py): Euclidean distance, nlinks = M = 16,
# ef.construction = ef.search = 200, each cell excluded from its own neighbors (works with BiocNeighbors 1.x and 2.x).
# Returns list(index, distance), both n x k with rownames(X); index = row numbers of X.
# ... is passed to findKNN, e.g. BPPARAM=BiocParallel::MulticoreParam(8) to parallelize the search.
build_hnsw_knn <- function(X, k=15, ef=200, ...)
{
   X = as.matrix(X)
   if (anyNA(X)) stop("X has NA values")
   knn = BiocNeighbors::findKNN(X, k=k, BNPARAM=BiocNeighbors::HnswParam(nlinks=16, ef.construction=ef, ef.search=max(ef, k+2)), ...)
   rownames(knn$index) = rownames(knn$distance) = rownames(X)
   knn
}

# KNN-distance-weighted average of score (as in distance_qc.py): in each row the weights fall linearly
# from ~1 for the nearest to 0 for the farthest neighbor and sum to 1 (equal weights if all distances tie).
# score is in rd.dat row order, knn.index/knn.distance as returned by build_hnsw_knn(rd.dat); NA scores propagate.
knn_average <- function(score, knn.index, knn.distance)
{
   if (nrow(knn.index) != length(score) || max(knn.index) > length(score) || !identical(dim(knn.index), dim(knn.distance))) {
      stop("knn.index/knn.distance must be computed on rd.dat itself (one row per row of rd.dat, values = row numbers of rd.dat)")
   }
   if (!is.null(rownames(knn.index)) && !identical(rownames(knn.index), names(score))) {
      stop("rownames(knn.index) are not in the same order as rownames(rd.dat)")
   }
   w = apply(knn.distance, 1, max) - knn.distance
   w = w / (apply(w, 1, max) + 1e-10)
   rs = rowSums(w)
   w = w / rs
   w[which(rs == 0), ] = 1 / ncol(w)
   nbr.score = matrix(score[knn.index], nrow=nrow(knn.index))
   setNames(rowSums(nbr.score * w) / rowSums(w), names(score))
}

