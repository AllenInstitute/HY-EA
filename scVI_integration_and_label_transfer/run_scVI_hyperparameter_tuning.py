# NOTE: earlier scVI hyperparameter search (HEAD reference, 2,000 HVGs, no batch key); not the script that trained the paper's model. See README.md in this folder.
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

import scvi
import ray
from ray import tune
from scvi import autotune

import os


# Load reference data
adata_ref = sc.read("/data/Label_Transfer_Datasets/HEAD.ref.h5ad")

# Retrieve HVG
adata_ref_copy = adata_ref.copy()
sc.pp.normalize_total(adata_ref_copy, target_sum=1e4)
sc.pp.log1p(adata_ref_copy)
sc.pp.highly_variable_genes(adata_ref_copy, n_top_genes=2000, subset=True)

# Subset to HVG
adata_ref = adata_ref[:, adata_ref_copy.var_names].copy()

# Prepare model
model_cls = scvi.model.SCVI
model_cls.setup_anndata(adata_ref)
scvi_tuner = autotune.ModelTuner(model_cls)

# Prepare hyperparameters
search_space = {
    "n_hidden": tune.choice([64, 128, 256]), 
    "n_layers": tune.choice([1, 2, 3]), 
    "lr": tune.loguniform(1e-4, 1e-2), 
}

ray.init(log_to_driver=True)
results = scvi_tuner.fit(
    adata_ref, 
    metric="validation_loss", 
    search_space=search_space, 
    num_samples=18, 
    max_epochs=100, 
    resources={"cpu": 64, "gpu": 4}, 
)

print(results.model_kwargs)
print(results.train_kwargs)
print(results)

