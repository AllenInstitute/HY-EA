# NOTE: earlier scVI training script (input /data/HYEA_v4/HYEA.h5ad, batch_key 'batch'); not the script that trained the paper's model. See README.md in this folder.
import os

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scvi


# Initialize hyperparameters
dataset = 'HYEA_v4'
dataset_path = '/data/HYEA_v4/HYEA.h5ad'
model_size = 'xlarge'
batch_key = 'batch'
outdir = f"/results/scvi_{model_size}_{dataset}/scvi_BICCN_ref_model/"
os.makedirs(outdir, exist_ok=True)

# Load reference data
adata_ref = sc.read(dataset_path)
scvi.model.SCVI.setup_anndata(
    adata_ref, 
    batch_key=batch_key, 
)

# Initialize model architecture
if model_size == 'medium':
    arches_params = dict(
        n_hidden=128, 
        n_layers=2, 
        n_latent=32, 
    )
elif model_size == 'large':
    arches_params = dict(
        n_hidden=256, 
        n_layers=3, 
        n_latent=32, 
    )
elif model_size == 'xlarge':
    arches_params = dict(
        n_hidden=512, 
        n_layers=4, 
        n_latent=32, 
    )
else:
    arches_params = dict(
        n_hidden=128, 
        n_layers=1, 
        n_latent=10, 
    )
scvi_ref_model = scvi.model.SCVI(adata_ref, **arches_params)

# Train model for up to 6000 epochs
scvi_ref_model.train(
    max_epochs=2048, 
    early_stopping=True, 
    # enable_checkpointing=True, 
    default_root_dir=outdir, 
    check_val_every_n_epoch=1, 
)

# Save model
scvi_ref_model.save(outdir, save_anndata=True, overwrite=True)
