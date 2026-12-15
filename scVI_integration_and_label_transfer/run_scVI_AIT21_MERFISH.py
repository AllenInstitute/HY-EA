# run_scVI_AIT21_MERFISH.py  (original file name: run_scVI_AIT21_Mac400.py)
#
# scVI integration of the behavior MERFISH dataset with the HY-EA reference scRNA-seq
# (Methods, "scVI integration, label transfer, and 2nd data QC (behavior MERFISH)";
# Extended Data Fig. 15b-c). Run as a Code Ocean capsule (/data, /results mounts).
#
# Input : HY_EA.AIT21_MERFISH h5ad = 295,448 reference neurons + 553,993 MERFISH neurons
#         (849,441 cells), raw counts, 491 MERFISH-panel genes (9 IEGs removed), obs column
#         'tech' = MERFISH / sc10Xv2 / sc10Xv3.
# Model : scvi-tools 1.0.4; batch_key = 'tech' (3 batches); n_hidden 256, n_layers 3,
#         n_latent 32 ('large', set by the loop on the line `for model_size in ['large']`);
#         ZINB, gene dispersion; up to 2,048 epochs with early stopping; seed 1.
#         NOTE: model_size = 'xlarge' near the top only names the output folder
#         (outdir is built before the loop), so the saved model is in
#         /results/scvi_xlarge_AIT21_HY_EA/scvi_ref_model/ although it is a 'large' model.
#         The deposited model.pt (in that folder) confirms 256 x 3, 32 latent, 491 genes,
#         849,441 cells, batch_key 'tech'.
# Output: X_scVI.csv in /root/capsule/results/AIT21_HY_EA_large_integration_results/
#         (latent space used for RF label transfer) and the saved model (+ adata.h5ad).
#
# Code below is unchanged from the version used for the paper.

import os

import numpy as np
import pandas as pd
import scanpy as sc
import anndata
import scvi
from scipy.sparse import csr_matrix

ref_path ='/data/HY_EA_AIT21/HY_EA.AIT21_Mfish.wo_ieg.h5ad'
dataset = 'AIT21_HY_EA'


'''
# Use custom configuration
model_size = 'custom'
n_hidden = Number of nodes per hidden layer
n_layers = Number of hidden layers
n_latent = Number of latent dimensions
'''
model_size = 'xlarge'
max_epochs = 2048
outdir = f"/results/scvi_{model_size}_{dataset}/scvi_ref_model/"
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
    batch_key='tech',
    #continuous_covariate_keys=['gene.counts', 'qc.score']
)

for model_size in ['large']:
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
   