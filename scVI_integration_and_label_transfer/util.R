#' GNU datetime
#'
#' @param tz="America/Los_Angeles" (Timezone from tzdb)
#' @param flush=FALSE (Flush datetime)
#'
#' @return datetime (character)
#' @export
#'
#' @examples
datetime = function(tz="America/Los_Angeles", flush=FALSE) {
    return(format(Sys.time(), "%a %b %d %X %Z %Y", tz=tz))
}


#' Read dense anndata from h5ad format (genes x cells)
#'
#' @param file_path                        (Path to h5ad file)
#' @param add_celltype_annotations=FALSE   (Boolean for loading cell type annotations)
#' @param celltype_column='cl'             (Column name for cell type annotations)
#'
#' @return Seurat object
#' @export
#'
#' @examples
read_h5ad_into_seurat <- function(file_path, add_celltype_annotations=FALSE, celltype_column='cl') {
    # Load anndata
    adata = read_h5ad(file_path)

    # Create Seurat object from counts
    seurat_object = CreateSeuratObject(adata$X)

    # Add celltype annotations
    if (add_celltype_annotations) {
        celltypes = adata$var[[celltype_column]]
        names(celltypes) = colnames(adata$X)
        seurat_object$seurat_annotations = celltypes
        rm(celltypes)
    }
    
    rm(adata)
    gc()
    return(seurat_object)
}


#' Read dense anndata from h5ad format (genes x cells)
#'
#' @param dir_path (path to directory containing batch anndatas)
#' @param add_celltype_annotations=FALSE (Toggle loading cell type annotations from $var$cluster_label)
#' @param celltype_column='cl'             (Column name for cell type annotations)
#' @param nthreads=10 (Uses parallelization if nthreads > 1)
#' @param max_batches=10 (Max number of batches to read)
#'
#' @return Seurat object
#' @export
#'
#' @examples
read_h5ad_batches_into_seurat <- function(dir_path, add_celltype_annotations=FALSE, celltype_column='cl', nthreads=10, max_batches=10) {
    # Toggle parallelization
    if (nthreads > 1) {
        # Set number of threads
        library(foreach)
        library(doParallel)
        registerDoParallel(nthreads)

        # Retrieve batches in parallel
        my_sos = foreach(file_name=list.files(dir_path)[1:min(max_batches, length(list.files(dir_path)))], .combine='c') %dopar% {
            read_h5ad_into_seurat(paste0(dir_path, file_name), add_celltype_annotations, celltype_column)
        }
        
        # Merge seurat objects
        return(merge(my_sos[[1]], y = my_sos[2:length(my_sos)], project = "parallel"))
    } else {
        # Retrieve batches in series
        my_sos = c()
        for (file_name in list.files(dir_path)[1:min(max_batches, length(list.files(dir_path)))]) {
            temp_so = read_h5ad_into_seurat(paste0(dir_path, file_name), add_celltype_annotations, celltype_column)
            my_sos = append(my_sos, temp_so)
            rm(temp_so)
            gc()
        }

        # Merge seurat objects
        return(merge(my_sos[[1]], y = my_sos[2:length(my_sos)], project = "series"))
    }
}


#' Read dense anndata from h5ad format (genes x cells)
#'
#' @param dir_path (path to directory containing directory for batch anndatas)
#' @param prefix (directory name for batch anndatas and prefix for each batch anndata, e.g. dir_path/prefix/prefix_{index}.h5ad)
#' @param indices (indices to use for batch anndatas)
#' @param add_celltype_annotations=FALSE (Toggle loading cell type annotations from $var$cluster_label)
#' @param celltype_column='cl'             (Column name for cell type annotations)
#' @param nthreads=10 (Uses parallelization if nthreads > 1)
#'
#' @return Seurat object
#' @export
#'
#' @examples
read_h5ad_batches_into_seurat_by_indices <- function(dir_path, prefix, indices, add_celltype_annotations=FALSE, celltype_column='cl', nthreads=10) {
    # Toggle parallelization
    if (nthreads > 1) {
        # Set number of threads
        library(foreach)
        library(doParallel)
        registerDoParallel(nthreads)

        # Retrieve batches in parallel
        my_sos = foreach(file_path=paste0(dir_path, '/', prefix, '/', prefix, '_', indices, '.h5ad'), .combine='c') %dopar% {
            read_h5ad_into_seurat(file_path, add_celltype_annotations, celltype_column)
        }
        
        # Merge seurat objects
        return(merge(my_sos[[1]], y = my_sos[2:length(my_sos)], project = "parallel"))
    } else {
        # Retrieve batches in series
        my_sos = c()
        for (file_path in paste0(dir_path, '/', prefix, '/', prefix, '_', indices, '.h5ad')) {
            temp_so = read_h5ad_into_seurat(file_path, add_celltype_annotations, celltype_column)
            my_sos = append(my_sos, temp_so)
            rm(temp_so)
            gc()
        }

        # Merge seurat objects
        return(merge(my_sos[[1]], y = my_sos[2:length(my_sos)], project = "series"))
    }
}


#' Read dense anndata from h5ad format (genes x cells)
#'
#' @param dir_path (path to directory containing directory for batch anndatas in genes x cells format)
#' @param prefix (directory name for batch anndatas and prefix for each batch anndata, e.g. dir_path/prefix/prefix_{index}.h5ad)
#' @param indices (indices to use for batch anndatas)
#'
#' @return anndata (genes x cells)
#' @export
#'
#' @examples
read_h5ad_batches_into_anndata_by_indices <- function(dir_path, prefix, indices) {
    # Retrieve batches in series
    my_sos = c()
    for (file_path in paste0(dir_path, '/', prefix, '/', prefix, '_', indices, '.h5ad')) {
        temp_so = t(read_h5ad(file_path))
        my_sos = append(my_sos, temp_so)
        rm(temp_so)
        gc()
    }

    # Concatenate anndatas
    return(t(anndata::concat(my_sos)))
}


#' Read dense anndata from h5ad format (genes x cells)
#'
#' @param dir_path (path to directory containing directory for batch anndatas)
#' @param prefix (directory name for batch anndatas and prefix for each batch anndata, e.g. dir_path/prefix/*.h5ad)
#' @param file_names (file_names to use for batch anndatas)
#' @param add_celltype_annotations=FALSE (Toggle loading cell type annotations from $var$cluster_label)
#' @param nthreads=10 (Uses parallelization if nthreads > 1)
#'
#' @return List of Seurat objects
#' @export
#'
#' @examples
read_h5ad_batches_by_file_names_into_list_of_preprocessed_seurat_objects <- function(dir_path, prefix, file_names, add_celltype_annotations=FALSE, celltype_column='cl', nthreads=10) {
    # Toggle parallelization
    if (nthreads > 1) {
        # Set number of threads
        library(foreach)
        library(doParallel)
        registerDoParallel(nthreads)

        # Retrieve batches in parallel
        my_sos = foreach(file_path=paste0(dir_path, '/', prefix, '/', file_names), .combine='c') %dopar% {
            temp_sos = read_h5ad_into_seurat(file_path, add_celltype_annotations, celltype_column)
            temp_sos = NormalizeData(temp_sos)
            temp_sos = FindVariableFeatures(temp_sos)
            temp_sos
        }
        
        # Return seurat objects
        return(my_sos)
    } else {
        # Retrieve batches in series
        my_sos = c()
        for (file_path in paste0(dir_path, '/', prefix, '/', file_names)) {
            temp_sos = read_h5ad_into_seurat(file_path, add_celltype_annotations, celltype_column)
            temp_sos = NormalizeData(temp_sos)
            temp_sos = FindVariableFeatures(temp_sos)
            my_sos[[file_path]] = temp_sos
        }

        # Return seurat objects
        return(my_sos)
    }
}


load_rdata <- function(file.name, num.values=1) {
  print(paste0('### Loading ', file.name))
  
  env <- new.env()
  
  values <- load(file.name, envir = env)
  
  if (length(values) > num.values) {
    stop(paste0('Error: expected ', num.values, ' values in ', file.name, ', but found: ', length(values)))
  }
  
  if (num.values == 1) {
    return(env[[values[1]]])
  }
  
  return(as.list(env))
}

load_hann_data <- function(data.dir, pattern='.*\\.rda') {
  rda_files <- dir(data.dir, pattern=pattern)
  
  if (length(rda_files) == 0) {
    stop(paste0('No files matching ', pattern, ' found in ', data.dir))
  }
  
  if (length(rda_files) > 1) {
    stop(paste0('More than one file matching ', pattern, ' found in ', data.dir, ': ', paste0(rda_files, collapse = ', ')))
  }
  
  file.to.load <- file.path(data.dir, rda_files[1])
  return(load_rdata(file.to.load, num.values = 1))
}

load_hann_train_list <- function() {
  load_hann_data('/data/HANN-MarkerIndex/AIT17.0_mouse', 'train\\.list\\..*\\.rda')
}

load_hann_query_data <- function() {
  load_hann_data('/data/HANN-QueryData')
}
