# run_scVI_AIT21.py
#
# scVI training of the paper's integration model (Methods, "scVI integration"; ED Fig. 6):
# AIT21 reference + behavior snRNA-seq + 27 published datasets, 6,000 highly variable genes.
# Run as a Code Ocean capsule (/data, /results and /root/capsule are the capsule's mount points):
# run 1928171 (computation 6ef287ba-d16a-414e-ae35-92a9663150c6), Python 3.11, scvi-tools 1.0.4,
# NVIDIA A10G GPU; early stopping on elbo_validation (patience 45) after epoch 432 of 2,048.
#
# Input : HY_EA.AIT21_F.HVG.h5ad (R/final_revision/1_data_prep/Step_3_scVI_data_prep_v3.R, Case #1).
# Model : batch_key 'Dataset' (30 batches); 'xlarge' = n_hidden 512, n_layers 4, n_latent 32;
#         up to 2,048 epochs with early stopping; seed 1.
# Output: X_scVI.csv (latent space) and the saved model with adata.h5ad, read by
#         R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R.
#
# Code below is unchanged from the version used for the paper.

import os

import numpy as np
import pandas as pd
import scanpy as sc
import anndata
import scvi
from scipy.sparse import csr_matrix

ref_path ='/data/scVI_input/HY_EA.AIT21_F.HVG.h5ad'
dataset = 'AIT21_HY_EA_F_HVG'


'''
# Use custom configuration
model_size = 'custom'
n_hidden = Number of nodes per hidden layer
n_layers = Number of hidden layers
n_latent = Number of latent dimensions
'''
model_sizes = ['xlarge']
max_epochs = 2048
outdir = f"/results/scvi_{model_sizes}_{dataset}/scvi_ref_model/"
os.makedirs(outdir, exist_ok=True)

original_cluster_labels = 'original_cluster_labels'
results_dir = f"/root/capsule/results/{dataset}_integration_results"
os.makedirs(f"{results_dir}", exist_ok=True)

# Load reference data
print("reading input", flush=True)
adata_ref = sc.read(ref_path)
adata_ref.X = csr_matrix(adata_ref.X).astype('u4')

adata_ref_var_names = adata_ref.var_names

# Subset to HVG
adata = adata_ref
del adata_ref
for col in adata.obs:
   adata.obs[col] = [str(_) for _ in adata.obs[col]]

scvi.settings.seed = 1
scvi.model.SCVI.setup_anndata(
    adata, 
    batch_key='Dataset',
    #continuous_covariate_keys=['gene.counts', 'qc.score']
)

for model_size in model_sizes:
   # Initialize model architecture
   if model_size == 'default':
      n_hidden = 128
      n_layers = 1
      n_latent = 10
   elif model_size == 'medium':
      n_hidden = 128
      n_layers = 2
      n_latent = 32
   elif model_size == 'large':
      n_hidden = 256
      n_layers = 3
      n_latent = 32
   elif model_size == 'xlarge':
      n_hidden = 512
      n_layers = 4
      n_latent = 32
   #
   arches_params = dict(
      n_hidden=n_hidden, 
      n_layers=n_layers, 
      n_latent=n_latent, 
   )
   #
   results_dir = f"/root/capsule/results/{dataset}_{model_size}_integration_results"
   os.makedirs(f"{results_dir}", exist_ok=True)
   #
   #
   scvi.settings.seed = 1
   scvi_ref_model = scvi.model.SCVI(adata, **arches_params)
   # Train model for up to 2048 epochs
   scvi.settings.seed = 1
   print("training")
   scvi_ref_model.train(
      max_epochs=max_epochs, 
      early_stopping=True, 
      # enable_checkpointing=True, 
      default_root_dir=outdir, 
      check_val_every_n_epoch=1, )
# Save latent space
   print("Saving latent space", flush=True)
   adata.obsm[f"X_scVI"] = scvi_ref_model.get_latent_representation()
   X_scVI_df = pd.DataFrame(adata.obsm['X_scVI'], index=adata.obs_names)
   X_scVI_df.to_csv(f"{results_dir}/X_scVI.csv")
# Save model
   print("Saving model", flush=True)
   scvi_ref_model.save(outdir, save_anndata=True, overwrite=True)
   