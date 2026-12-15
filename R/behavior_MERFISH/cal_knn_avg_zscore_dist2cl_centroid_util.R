# cal_knn_avg_zscore_dist2cl_centroid_util.R
#
# Mapping-quality helper used by run_cal_knn_avg_zscore_MERFISH.R (behavior MERFISH QC).
# Author: CK Lee (Allen Institute), who agreed to its deposit (2026-12-15). This is the original
# version; Step_4 (snRNA-seq) uses the rewritten cal_knn_avg_zscore_dist2cl_centroid_util_new.R, and
# superseded/R/Source_file/cal_knn_avg_zscore_dist2cl_centroid_util_DW.R is another variant.
#
# What it computes for each cell in rd.dat (here the MERFISH and reference cells together):
#   raw.zscore - distance to the MEDIAN of all cells with the same label (dist_method "cor":
#                (1 - Pearson r)/2; "Euclidean" also possible), z-scored within zlabel.
#   avg.zscore - mean of raw.zscore over the cell's 15 nearest neighbours (knn.index).
# NOTE: in knn_average() the neighbour row numbers (positions in rd.dat) index the score vector,
#   but the scores come back from zscore_within_label() grouped by label, not in rd.dat order, so
#   avg.zscore averages the scores of the wrong cells. raw.zscore, the value the figure scripts
#   filter on (raw.zscore < 1.25), is not affected.
# NOTE: side effects in the working directory: this.my_dist_zscore.list.rda, and cached blocks
#   .my.avgzscore_<i>_<n>.rda that knn_average() reuses if present (delete them before a re-run).
# NOTE: label_cl.df and zlabel are the same column here (supertype); with a tibble cl.df, the label
#   lookup in zscore_within_label() works only when each zlabel group holds one label, as here.
#
# Code below is unchanged from the version used for the paper.

cal_knn_avg_zscore_dist <- function(
   rd.dat,                # latent space
   cl,                    # mapped label
   label_cl.df,           # cl.df column for mapped label
   cl.df,                 # cluster level taxonomy data.frame (AIT21 or WMB consensus ...)
   knn.index=NULL,        # knn.index among samples in rd.dat
   dist_method="cor",     # distance metric ('cor' or 'Euclidean')
   zlabel="subclass"      # mean/sd estimate level .. one of the columns in data.frame cl.df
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
   cl.label.df = cl.df[, c(label_cl.df, zlabel)] %>% unique()
   colnames(cl.label.df) = c("cl", zlabel)

   print("# calculating... distance to cluster centroid")
   RFmapped_cl.dist = cal_dist2cl_centroid(rd.dat, cl, dist_method)
   my_dist = RFmapped_cl.dist[match(names(cl), RFmapped_cl.dist$sample_id), "my_dist"]
   names(my_dist) = names(cl)

   print("# calculating... zscore of distance to cluster centroid")
   my_dist_zscore.list = zscore_within_label(cl, my_dist, cl.label.df, sd.thr=NA, my_label=zlabel)

   save(my_dist_zscore.list, file="this.my_dist_zscore.list.rda")
   knn_avg_zscore = list()
   for (lbl in zlabel) {   
      print("# knns-averaging ")
      knn_avg_zscore[[lbl]] = knn_average (my_dist_zscore.list[[lbl]], knn.index, rd.dat, blksize=10000, NC=25) 
   }

   avg.df = knn_avg_zscore[[lbl]]
   avg.zscore = avg.df$avgzscore
   names(avg.zscore) = avg.df$sample_id

   raw.zscore = my_dist_zscore.list[[lbl]]
   
   out = data.frame(sample_id=names(raw.zscore), raw.zscore=raw.zscore, avg.zscore=avg.zscore[names(raw.zscore)])
   return(out)
}



cal_dist2cl_centroid <- function(rd.dat, cl, my_methods=c("Euclidean", "cor")) 
{
   require(foreach)
   require(doMC)
   registerDoMC(25)

   labels = unique(as.character(cl))

   mmm = my_methods
   if (mmm %in% c('euc', 'Euclidean')) {
      label_order_euc = c()
      blksize=1000
      nblks = ceiling(length(labels)/blksize)
      for (iii in 1:nblks ) {
         start = (iii-1)*blksize + 1
         stop = iii*blksize
         if (stop > length(labels)) stop=length(labels)
         iii_label_order_euc <- foreach (i=start:stop, .combine='rbind') %dopar% {
            cat(i, start, stop, '\r')
            i.label = labels[i]
            i.sample = names(cl)[as.character(cl)==i.label]
            i.common = intersect(i.sample, rownames(rd.dat))
            i.rd = rd.dat[match(i.common,rownames(rd.dat)),] 
            i.centroid = apply(i.rd, 2, median)
            if (nrow(i.rd) > 10000) {
               i.dist=c()
               mblks = ceiling(nrow(i.rd)/10000)
               for (mmm in 1:mblks) {
                   mstart=(mmm-1)*10000 + 1; mend=mmm*10000 
                   if (mend>nrow(i.rd)) mend=nrow(i.rd)
                   m.common = i.common[mstart:mend]
                   m.rd = i.rd[mstart:mend,]
                   m.dist = dist(rbind(i.centroid, m.rd), method="euclidean")[1:length(m.common)]
                   names(m.dist) = m.common
                   i.dist = c(i.dist, m.dist)
               }
            } else {
               i.dist = dist(rbind(i.centroid, i.rd), method="euclidean")[1:length(i.common)]
               names(i.dist) = i.common
            }
            i.df = data.frame(sample_id=i.common, my_dist=i.dist)
         }
         label_order_euc = rbind(label_order_euc, iii_label_order_euc)
      }
      label_order = label_order_euc
   }
   if (mmm %in% c('cor', 'Correlation')) {
      mycor <- function(x) {
         if (nrow(x)> 50000) {
            x1 = x[1,]
            x = x[-1,]
            nblk = ceiling((nrow(x)-1)/50000)
            tmpout = c()
            for (k in 1:nblk) {
               kstart = 1 + (k-1)*50000
               kstop = k*50000
               if (kstop>nrow(x)) kstop=nrow(x)
               xx = rbind(x1, x[kstart:kstop,])
               y = t(xx)
               out = (1 - cor(y))/2
               tmpout = c(tmpout, out[,1][-1])
            } 
            names(tmpout) = rownames(x)
         } else {
            y = t(x)
            out = (1 - cor(y))/2
            tmpout = out[,1][-1]
            names(tmpout) = rownames(x)[-1]
         }
         return(tmpout)
      } # mycor

      label_order <- foreach (i=1:length(labels), .combine='rbind') %dopar% {
         cat(i, '\r')
         i.label = labels[i]
         i.sample = names(cl)[as.character(cl)==i.label]
         i.common = intersect(i.sample, rownames(rd.dat))
         i.rd = rd.dat[match(i.common,rownames(rd.dat)), ]
         i.centroid = apply(i.rd, 2, median)
         i.dist = mycor(rbind(i.centroid, i.rd))
         i.order = order(i.dist, decreasing=FALSE)
         i.df = data.frame(sample_id=i.common, my_dist=i.dist)
         i.df
      }
   } # correlation
   return(label_order)
}

zscore_within_label <- function(cl, my_dist,cl.df,sd.thr=NA, my_label) 
{
   require(foreach)
   require(doMC)
   registerDoMC(25)
   out = list()
   for (lll in my_label) {
      labels = unique(as.character(as.matrix(cl.df[match(unique(cl), cl.df$cl), lll])))
      all.sd = sd(my_dist[names(cl)])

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
            if (!is.na(sd.thr)) if (lbl.sd < sd.thr) lbl.sd=all.sd 
            if (is.na(lbl.sd) || lbl.sd==0.0) {
               lbl.cluster_dist.zscore_lbl = rep(0.0, length(lbl.sample_id)) 
            } else {
               lbl.cluster_dist.zscore_lbl =(lbl.cluster_dist-lbl.mean)/lbl.sd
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



knn_average <- function (score, knn.index, rd.dat, blksize=1000, NC=25, querystr='my', reverse=FALSE) 
{
   require(foreach)
   require(doMC)
   registerDoMC(NC)

   print("# take knn average of dist.zscore")
   print("# 	 knn over all ")
   if (is.null(knn.index)) {
      library(BiocNeighbors)
      knn.result <- RANN::nn2(data=rd.dat, k=15)
      save(knn.result, file=paste0(querystr, ".knn.result.this.rda"))
      knn.index = knn.result$nn.idx
      rownames(knn.index) = rownames(rd.dat)
   }

   print("      average ") 
   ZSCORE = matrix(score,nrow=1,ncol=length(score))
   colnames(ZSCORE) = names(score)

   nsample = nrow(knn.index)
   nblk = ceiling(nsample/blksize)
   knn_avg_zscore <- foreach (i=1:nblk, .combine='rbind') %dopar% {
      if (reverse) (i=nblk-i+1)
      cat (i, ' / ', nblk, '\r')
      i.start = (i-1)*blksize + 1
      i.stop = i*blksize
      if (i.stop > nsample) i.stop = nsample
 
      i.result.FN = paste0(".", querystr, ".avgzscore_", i, "_", nblk, ".rda")
      if (!file.exists(i.result.FN)) {
         i.knn.MASK = matrix(0, nrow=(i.stop-i.start+1), ncol=length(score))
         rownames(i.knn.MASK) = rownames(knn.index)[i.start:i.stop]
   
         for (j in 1:(i.stop-i.start+1)) {
            i.knn.MASK[j, knn.index[i.start-1+j,]] = 1
         }
         i.zscore = i.knn.MASK %*% t(ZSCORE)
         i.N = ncol(knn.index) #apply(i.knn.MASK, 1, sum)
         i.avgzscore = i.zscore / i.N
         i.avgzscore = data.frame(sample_id =rownames(i.knn.MASK), avgzscore=i.avgzscore)
         save(i.avgzscore, file=i.result.FN)
      } else {
         load(file=i.result.FN)
      }
      i.avgzscore
   }

   print(head(knn_avg_zscore))
   return(knn_avg_zscore)
}

