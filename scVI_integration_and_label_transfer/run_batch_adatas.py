import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

import os
import gc

# Load hyperparameters
file_path = '/data/HANN-Query_snRNAseq_data/big.dat.ordered.h5ad'
prefix = file_path.split('/')[-1].removesuffix('.h5ad')
batch_size = int(5e4)
outdir = '/scratch'
os.makedirs(outdir, exist_ok=True)
adata = sc.read_h5ad(file_path)

index = 0
while index * batch_size < len(adata.obs):
    print(index)
    acopy = adata[index * batch_size : (index + 1) * batch_size].copy().T
    acopy.write_h5ad(f"{outdir}/{prefix}.{index}.h5ad", as_dense='X')
    index += 1
    del acopy
    gc.collect()
