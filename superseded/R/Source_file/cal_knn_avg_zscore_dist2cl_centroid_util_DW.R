# cal_knn_avg_zscore_dist2cl_centroid_util_DW.R
# SUPERSEDED in the final revision; kept for the record only (see superseded/README.md).
# This version found nearest neighbors with RANN::nn2. The final version uses HNSW search
# (BiocNeighbors): R/final_revision/2_label_transfer_QC/cal_knn_avg_zscore_dist2cl_centroid_util_new.R.
# Helper/utility function sourced by the HY-EA R analysis scripts. See README.
# External data paths, where present, are placeholders ("path/to/...").

cal_knn_avg_zscore_dist_nh <- function(
   ref.cl.centroid_list=NULL,       # cl.centroid of reference data
   rd.dat_list,                # latent space
   cl_list=NULL,                    # mapped label
   label_cl.df,           # cl.df column for mapped label
   cl.df,                 # cluster level taxonomy data.frame (AIT21 or WMB consensus ...)
   knn.index_list=NULL,        # knn.index among samples in rd.dat
   dist_method="cor",     # distance metric ('cor' or 'Euclidean')
   zlabel="subclass",      # mean/sd estimate level .. one of the columns in data.frame cl.df
   K=15,
   trim=0,
   nh7=nh7
) {
   
if (0) {

#knn_avg_zscore_cor = cal_knn_avg_zscore_dist_nh(all.cl.centroid.nh, all.rd.nh, all.cl.nh, 'cl', cl.df.v4, knn.index_list=NULL, dist_method="cor", zlabel="subclass")

ref.cl.centroid_list = all.cl.centroid.nh
rd.dat_list= all.rd.nh
cl_list= all.cl.nh
label_cl.df='cl'
cl.df=cl.df.v4
knn.index_list=NULL
dist_method="cor"
zlabel="subclass"
K=15
trim=0

}

   if (!file.exists(paste0("QC.nh.dist.zscore_", dist_method, ".rda"))) {
      print("# calculating... distance to cluster centroid at neighborhood level latent space")
      out = cal_dist2cl_centroid_nh(ref.cl.centroid_list, rd.dat_list, cl_list, dist_method, trim)
      cl  = out$cl 
      cl.dist = out$dist 
      ref.cl.centroid = out$ref.cl.centroid 
   
      if (is.factor(cl)) {tmp = names(cl) ; cl = as.character(cl) ; names(cl) = tmp }
      cl.label.df = cl.df[, c(label_cl.df, zlabel)] %>% unique()
      cl.label.df$cl = paste0("cl_", cl.label.df$cl)
      colnames(cl.label.df) = c("cl", zlabel)

      my_dist = cl.dist[match(names(cl), cl.dist$sample_id), "my_dist"]
      names(my_dist) = names(cl)

      my_dist_zscore.list = zscore_within_label(cl, my_dist, cl.label.df, sd.thr=NA, my_stat_label=zlabel)
      raw.zscore = my_dist_zscore.list[[zlabel]]
      raw.zscore.ordered = raw.zscore[names(my_dist)]
      save(my_dist, raw.zscore.ordered, my_dist_zscore.list, file=paste0("QC.nh.dist.zscore_", dist_method, ".rda"))
   } else {
      load(paste0("QC.nh.dist.zscore_", dist_method, ".rda"))
   }

   library(BiocNeighbors)

   if (is.null(knn.index_list)) {
      foreach(i=1:7, .combine='rbind') %dopar% {
         this.nh = nh7[i]
         if (!file.exists(paste0("QC.nh.cor.knn.result.", this.nh, ".rda"))) {
            print(paste(this.nh, "calculating knn.index"))
            rd.dat = rd.dat_list[[this.nh]]
            knn.result <- RANN::nn2(data=rd.dat, k=15)
            save(knn.result, file=paste0("QC.nh.cor.knn.result.", this.nh, ".rda"))
         } else {
            print(paste(this.nh, "knn.index exists"))
         }
      }
      knn.index_nh = list()
      knn.sample_id_all = c()
      for (this.nh in nh7) {
         rd.dat = rd.dat_list[[this.nh]]
         load(paste0("QC.nh.", "cor", ".knn.result.", this.nh, ".rda"))
         knn.index = knn.result$nn.idx
         rownames(knn.index) = rownames(rd.dat)
         knn.index_nh[[this.nh]] = knn.index
         knn.sample_id = apply(knn.index,2,function(x){rownames(knn.index)[x]})
         rownames(knn.sample_id) = rownames(knn.index)
         knn.sample_id_all = rbind(knn.sample_id_all, knn.sample_id)
      }

   } else {
      library(MatrixGenerics)
      load(knn.index_list)
      m.obs = as.data.frame(fread("path/to/multiome.qc.obs.csv", header=T))
      qc.sample_id = m.obs$cell_member
      refFN = "path/to/conservative_dataset_V2.nneg.h5ad.SoloQC_scVI.csv"
      rd = as.data.frame(fread(refFN, header=T))
      rd.sample_id = rd[[1]]
      rd = rd[, -1]
      rownames(rd) = rd.sample_id
      common = intersect(qc.sample_id, intersect(m.obs$cell_member,rd.sample_id))

   }
   knn.index = knn.result[[1]]
   rownames(knn.index) = common 
   knn.distance = knn.result[[2]]
   rownames(knn.distance) = common
   w = knn.distance
   w = w - rowMaxs(w)
   w = -w/rowMaxs(abs(w))
   w = w/rowSums(w)

   sdx = match(rownames(knn.index), names(my_dist))
   print("should match")
   print(table(sdx == 1:length(sdx)))
   my_dist = my_dist[sdx]

   raw.zscore.ordered = raw.zscore.ordered[sdx]
   score = raw.zscore.ordered
   score2 = cbind(score,score) ; colnames(score2) = c("score", "dummy")

   library(scrattch.bigcat)
   avscore2.avg = impute_knn(knn.index, names(my_dist), dat=score2, transpose_input=TRUE, transpose_output=TRUE,w=w[row.names(knn.index),])
   knn_avg_zscore = avscore2.avg[,"score"]

   out = data.frame(sample_id=names(raw.zscore.ordered), raw.dist=my_dist, raw.zscore=raw.zscore.ordered,
                    avg.zscore=knn_avg_zscore)

   return(out)
}


cal_knn_avg_zscore_dist <- function(
   ref.cl.centroid=NULL,       # cl.centroid of reference data
   rd.dat,                # latent space
   cl=NULL,                    # mapped label
   label_cl.df,           # cl.df column for mapped label
   cl.df,                 # cluster level taxonomy data.frame (AIT21 or WMB consensus ...)
   knn.index=NULL,        # knn.index among samples in rd.dat
   dist_method="cor",     # distance metric ('cor' or 'Euclidean')
   zlabel="subclass",      # mean/sd estimate level .. one of the columns in data.frame cl.df
   K=15,
   trim=0
) 
{
if (0) {
ref.cl.centroid 
rd.dat=ref.rd
cl=ref.cl
label_cl.df='cl'
cl.df=cl.df.v4 
knn.index=knn.idx.sorted
dist_method="cor"
zlabel="subclass"

   rd.dat=pred.ms.rd
   cl=NULL
   label_cl.df='cl'   # cl.df column for mapped label
   cl.df=cl.df.vis         # cluster level taxonomy data.frame (AIT21 or WMB consensus ...)
   knn.index=knn.index        # knn.index among samples in rd.dat
   dist_method="cor"     # distance metric ('cor' or 'Euclidean')
   zlabel="subclass"
   trim=0
}
   if (is.null(cl)) {
      require(foreach)
      require(doMC)
      registerDoMC(25)
      cl.each <- foreach(i=1:nrow(rd.dat), .combine='rbind') %dopar% {
         cat(i, '/', nrow(rd.dat), '\r')
         i.dist = as.matrix(dist(rbind(rd.dat[i,], ref.cl.centroid)))[1,]
         i.cl.dist = i.dist[-1]
         i.cl = data.frame(sample_id=names(i.dist)[1], label=names(i.cl.dist)[which.min(i.cl.dist)])
         i.cl
      } 
      cl = cl.each$label
      names(cl) = cl.each$sample_id
      cl = cl[rownames(rd.dat)]
   }

   if (is.factor(cl)) {tmp = names(cl) ; cl = as.character(cl) ; names(cl) = tmp }
   cl.label.df = cl.df[, c(label_cl.df, zlabel)] %>% unique()
   colnames(cl.label.df) = c("cl", zlabel)

   print("# calculating... distance to cluster centroid")
   RFmapped_cl.dist = cal_dist2cl_centroid(ref.cl.centroid, rd.dat, cl, dist_method, trim)
   my_dist = RFmapped_cl.dist[match(names(cl), RFmapped_cl.dist$sample_id), "my_dist"]
   names(my_dist) = names(cl)

   print("# calculating... zscore of distance to cluster centroid")
   my_dist_zscore.list = zscore_within_label(cl, my_dist, cl.label.df, sd.thr=NA, my_stat_label=zlabel)
   raw.zscore = my_dist_zscore.list[[zlabel]]
   raw.zscore.ordered = raw.zscore[names(my_dist)]
  save(my_dist, raw.zscore.ordered, my_dist_zscore.list, file=paste0("global_raw.dist.zscore_", dist_method, ".rda"))

   if (is.null(knn.index)) {
      library(scrattch.hicat)
      sampled = sample_cells(cl, 400)
      rd.dat.sampled = rd.dat[sampled,]
      rd.dat.query = rd.dat[setdiff(rownames(rd.dat),sampled),]
         
      library(BiocNeighbors)
      knn.result <- RANN::nn2(data=rd.dat.sampled, query=rd.dat.query, k=15)
      save(knn.result, file=paste0("ref.query.", dist_method, ".knn.result.global.rda"))
   
   } else {
      library(MatrixGenerics)
      load(knn.index)
     # knn.result = knn.index
   }
   knn.index = knn.result[[1]]
   rownames(knn.index) = rownames(rd.dat)
   knn.distance = knn.result[[2]]
   rownames(knn.distance) = rownames(rd.dat)
   w = knn.distance
   w = w - rowMaxs(w)
   w = -w/rowMaxs(abs(w))
   w = w/rowSums(w)

   sdx = match(rownames(knn.index), names(my_dist))
   print("should match")
   print(table(sdx == 1:length(sdx)))
   my_dist = my_dist[sdx]

   raw.zscore.ordered = raw.zscore.ordered[sdx]
   score = raw.zscore.ordered
   score2 = cbind(score,score) ; colnames(score2) = c("score", "dummy")

   library(scrattch.bigcat)
   avscore2.avg = impute_knn(knn.index, names(my_dist), dat=score2, transpose_input=TRUE, transpose_output=TRUE,w=w[row.names(knn.index),])
   knn_avg_zscore = avscore2.avg[,"score"]

   out = data.frame(sample_id=names(raw.zscore.ordered), raw.dist=my_dist, raw.zscore=raw.zscore.ordered,
                    avg.zscore=knn_avg_zscore)

   return(out)
}

cal_cl_centroid <- function(
   ref_scVI_FN="path/to/X_scVI.csv",
   cl_label = "v4_consensus.subclass" )
{
   print("preparing reference centroid")
   global.obs = as.data.frame(fread("path/to/WMB2.final.global.obs.csv", header=T))
   rd = as.data.frame(fread(ref_scVI_FN, header=T))
   rd.sample_id = rd[[1]]
   rd = rd[, -1]
   rownames(rd) = rd.sample_id
   common = intersect(global.obs$sample_id,rd.sample_id)
   
   ref.rd = rd[match(common,rd.sample_id),]
   ref.sample_id = rownames(ref.rd)
   
   ref.cl = as.character(global.obs[match(ref.sample_id, global.obs$sample_id), cl_label])
   names(ref.cl) = ref.sample_id

   ref.cl.centroid = unlist(apply( ref.rd, 2, function(x, y) {
                                       tmp=aggregate(x, list(y), mean) ;
                                       out=tmp$x ;
                                       names(out)=tmp$Group.1 ;
                                       return(out)
                                    }, ref.cl))
   return(ref.cl.centroid)
}
trimmed_mean <- function(x, trim) 
{
   out = mean(x, trim)
   return(out)
}


cal_dist2cl_centroid_nh <- function(ref.cl.centroid.nh, rd.dat.nh, cl.nh, my_methods=c("Euclidean", "cor"), trim=0) {

if (0) {
ref.cl.centroid.nh=ref.cl.centroid_list
rd.dat.nh=rd.dat_list
cl.nh=cl_list
my_methods='cor'
trim=0
}

   common.nh = intersect(names(ref.cl.centroid.nh), intersect(names(rd.dat.nh), names(cl.nh)))
   cl.dist.all = c()
   cl.all = c()
   ref.cl.centroid.all = c()
   for (this.nh in common.nh) {
      print(this.nh)
      ref.cl.centroid = ref.cl.centroid.nh[[this.nh]]
      rd.dat = rd.dat.nh[[this.nh]]
      cl = cl.nh[[this.nh]]
      if (length(unique(cl)) != nrow(ref.cl.centroid)) {
         print(length(unique(cl)))
         print(dim(ref.cl.centroid))
      }

      cl.dist = cal_dist2cl_centroid(ref.cl.centroid, rd.dat, cl, my_methods=my_methods, trim=trim) 
      cl.dist.all = rbind(cl.dist.all, cl.dist)

      cl.all = c(cl.all, cl)
      ref.cl.centroid.all = rbind(ref.cl.centroid.all, ref.cl.centroid)
   }
   out = list()
   out$dist = cl.dist.all
   out$cl = cl.all
   out$ref.cl.centroid = ref.cl.centroid.all
   return(out)
}

cal_dist2cl_centroid <- function(ref.cl.centroid, rd.dat, cl, my_methods=c("Euclidean", "cor"), trim=0) 
{
   require(foreach)
   require(doMC)
   registerDoMC(10)

   labels = unique(as.matrix(cl))
   # labels = unique(as.character(cl))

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
            i.centroid = ref.cl.centroid[i.label,] #apply(i.rd, 2, trimmed_mean, trim)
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
         i.centroid = ref.cl.centroid[i.label,] #apply(i.rd, 2, trimmed_mean, trim)
         i.dist = mycor(rbind(i.centroid, i.rd))
         i.order = order(i.dist, decreasing=FALSE)
         i.df = data.frame(sample_id=i.common, my_dist=i.dist)
         i.df
      }
   } # correlation
   return(label_order)
}

zscore_within_label <- function(cl, my_dist,cl.df,sd.thr=NA, my_stat_label) 
{
   require(foreach)
   require(doMC)
   registerDoMC(25)
   out = list()
   for (lll in my_stat_label) {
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
#
knn_average_k_nh <- function (score, knn.index, knn.sample_id) {
    score2 = cbind(score,score) ; colnames(score2) = c("score", "dummy")
    score2.avg = impute_knn(knn.index, knn.sample_id, dat=score2, transpose_input=TRUE, transpose_output=TRUE)#,w=w[row.names(knn.index),])
    return(score2.avg)
}
#
#

knn_average_k_nh_old <- function (score, knn.index, knn.sample_id, K=15, blksize=1000, NC=25, querystr='my', reverse=FALSE) 
{
if (0) {
score=raw.zscore.ordered
knn.index=knn.index.all
knn.sample_id=knn.sample_id_all
K=K
blksize=500 
NC=25 
querystr=paste0("QC.nh.ref.", dist_method, ".", K)
reverse=FALSE
}

   require(foreach)
   require(doMC)
   registerDoMC(NC)

   print("# take knn average of dist.zscore")
   print("# 	 knn over all ")

   dir.create("KNNAVG_NH")
   print("      average ") 
   ZSCORE = matrix(score,nrow=1,ncol=length(score))
   colnames(ZSCORE) = names(score)

   knn.index.sample_id = cbind(rownames(knn.sample_id), knn.sample_id[names(score),])[,1:K]

   nsample = nrow(knn.index.sample_id)
   nblk = ceiling(nsample/blksize)
   Nrun = 0#length(grep(paste0("_", nblk, ".rda"),grep(paste0(querystr, ".avgzscore_"), dir("KNNAVG", all.files=T), value=T)))
   while (Nrun != nblk) {
      knn_avg_zscore <- foreach (i=1:nblk, .combine='rbind') %dopar% {
         if (reverse) (i=nblk-i+1)
         cat (i, ' / ', nblk, '\r')
         i.start = (i-1)*blksize + 1
         i.stop = i*blksize
         if (i.stop > nsample) i.stop = nsample
    
         i.result.FN = paste0("KNNAVG_NH/", querystr, ".avgzscore_", i, "_", nblk, ".rda")
         if (!file.exists(i.result.FN)) {
            i.knn.MASK = matrix(0, nrow=(i.stop-i.start+1), ncol=length(ZSCORE))
            rownames(i.knn.MASK) = rownames(knn.index.sample_id)[i.start:i.stop]
            colnames(i.knn.MASK) = colnames(ZSCORE)
      
            for (j in 1:(i.stop-i.start+1)) {
               i.knn.MASK[j, knn.index.sample_id[i.start-1+j,]] = 1
            }
            i.zscore = i.knn.MASK %*% t(ZSCORE)
            i.N = ncol(knn.index.sample_id) #apply(i.knn.MASK, 1, sum)
            i.avgzscore = i.zscore / i.N
            i.avgzscore = data.frame(sample_id =rownames(i.knn.MASK), avgzscore=i.avgzscore)
            save(i.avgzscore, file=i.result.FN)
         } else {
            load(file=i.result.FN)
         }
         i.avgzscore
      }
      Nrun = length(grep(paste0("_", nblk, ".rda"),grep(paste0(querystr, ".avgzscore_"), dir("KNNAVG_NH", all.files=T), value=T)))
      print(paste("parallel processes return = ", Nrun, "/", nblk))
   }

   print(head(knn_avg_zscore))
   return(knn_avg_zscore)
}


knn_average_k <- function (score, knn.index, rd.dat, K=15, blksize=1000, NC=25, querystr='my', reverse=FALSE) 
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

   dir.create("KNNAVG")
   print("      average ") 
   ZSCORE = matrix(score,nrow=1,ncol=length(score))
   colnames(ZSCORE) = names(score)

   knn.index = cbind(1:nrow(knn.index), knn.index[names(score),])[,1:K]

   nsample = nrow(knn.index)
   nblk = ceiling(nsample/blksize)
   Nrun = 0#length(grep(paste0("_", nblk, ".rda"),grep(paste0(querystr, ".avgzscore_"), dir("KNNAVG", all.files=T), value=T)))
   while (Nrun != nblk) {
      knn_avg_zscore <- foreach (i=1:nblk, .combine='rbind') %dopar% {
         if (reverse) (i=nblk-i+1)
         cat (i, ' / ', nblk, '\r')
         i.start = (i-1)*blksize + 1
         i.stop = i*blksize
         if (i.stop > nsample) i.stop = nsample
    
         i.result.FN = paste0("KNNAVG/", querystr, ".avgzscore_", i, "_", nblk, ".rda")
         if (!file.exists(i.result.FN)) {
            i.knn.MASK = matrix(0, nrow=(i.stop-i.start+1), ncol=length(ZSCORE))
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
      Nrun = length(grep(paste0("_", nblk, ".rda"),grep(paste0(querystr, ".avgzscore_"), dir("KNNAVG", all.files=T), value=T)))
      print(paste("parallel processes return = ", Nrun, "/", nblk))
   }

   print(head(knn_avg_zscore))
   return(knn_avg_zscore)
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

   knn.index = cbind(1:nrow(knn.index), knn.index[names(score),])

   nsample = nrow(knn.index)
   nblk = ceiling(nsample/blksize)
#   Nrun = length(grep(paste("_", nblk, ".rda"),grep(paste0(".", querystr, ".avgzscore_"), dir(all.files=T), value=T)))
#   while (Nrun != nblk) {
      knn_avg_zscore <- foreach (i=1:nblk, .combine='rbind') %dopar% {
         if (reverse) (i=nblk-i+1)
         cat (i, ' / ', nblk, '\r')
         i.start = (i-1)*blksize + 1
         i.stop = i*blksize
         if (i.stop > nsample) i.stop = nsample
    
         i.result.FN = paste0(".", querystr, ".avgzscore_", i, "_", nblk, ".rda")
         if (!file.exists(i.result.FN)) {
            i.knn.MASK = matrix(0, nrow=(i.stop-i.start+1), ncol=length(ZSCORE))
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
#      Nrun = length(grep(paste("_", nblk, ".rda"),grep(paste0(".", querystr, ".avgzscore_"), dir(all.files=T), value=T)))
#      print(paste("parallel processes return = ", Nrun, "/", nblk))
#   }

   print(head(knn_avg_zscore))
   return(knn_avg_zscore)
}

