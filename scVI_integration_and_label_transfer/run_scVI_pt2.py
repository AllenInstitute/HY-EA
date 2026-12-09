# NOTE: earlier scVI test (HEAD reference and query, 2,000 HVGs, no batch key); not the script that trained the paper's model. See README.md in this folder.
import os

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scvi


# Load data
adata_ref = sc.read("/data/Label_Transfer_Datasets/HEAD.ref.h5ad")
adata_query = sc.read("/data/Label_Transfer_Datasets/HEAD.query.h5ad")

# Retrieve HVG
adata_ref_copy = adata_ref.copy()
sc.pp.normalize_total(adata_ref_copy, target_sum=1e4)
sc.pp.log1p(adata_ref_copy)
sc.pp.highly_variable_genes(adata_ref_copy, n_top_genes=2000, subset=True)

# Subset to HVG
adata_ref = adata_ref[:, adata_ref_copy.var_names].copy()
adata_query = adata_query[:, adata_ref_copy.var_names].copy()

# Save subset data
scvi.model.SCVI.setup_anndata(adata_ref)
dir_path = f"/results/scvi_training_results/"
os.makedirs(dir_path, exist_ok=True)
adata_ref.write_h5ad(f"{dir_path}/adata_ref.h5ad")
adata_query.write_h5ad(f"{dir_path}/adata_query.h5ad")

# Initialize model architecture
arches_params = dict(
    n_hidden=128, 
    n_layers=2, 
    n_latent=20, 
    use_layer_norm="both", 
    use_batch_norm="none", 
)
scvi_ref_model = scvi.model.SCVI(adata_ref, **arches_params)

# Train model for 8 x 25 epochs
scvi_ref_model.train(
    max_epochs=2000, 
    early_stopping=True, 
    enable_checkpointing=True, 
    default_root_dir=dir_path, 
    check_val_every_n_epoch=1, 
)

# Save model
dir_path = f"/results/scvi_training_results/scvi_ref_model_with_checkpoints/"
os.makedirs(dir_path, exist_ok=True)
scvi_ref_model.save(dir_path, overwrite=True)

# Load SCVI model
# dir_path = "/data/scvi_training_results_default/scvi_ref_model_with_checkpoints/"
# scvi_ref_model = scvi.model.SCVI.load(dir_path, adata_ref)

# Train scanVI model
adata_ref.obs["labels_scanvi"] = adata_ref.obs["cl"].values
scanvi_ref_model = scvi.model.SCANVI.from_scvi_model(
    scvi_ref_model, 
    unlabeled_category="Unknown", 
    labels_key="labels_scanvi", 
)
scanvi_ref_model.train(
    max_epochs=200, 
    early_stopping=True, 
)

# Save model
dir_path = "/results/scanvi_ref_model/"
os.makedirs(dir_path, exist_ok=True)
scanvi_ref_model.save(dir_path, overwrite=True)

# Train query model
scvi.model.SCANVI.prepare_query_anndata(adata_query, scanvi_ref_model)
scanvi_query_model = scvi.model.SCANVI.load_query_data(
    adata_query, 
    scanvi_ref_model, 
)
scanvi_query_model.train(
    max_epochs=200, 
    plan_kwargs=dict(weight_decay=0.0), 
    check_val_every_n_epoch=1, 
    early_stopping=True, 
)

# Save model
dir_path = "/results/scanvi_query_model/"
os.makedirs(dir_path, exist_ok=True)
scanvi_query_model.save(dir_path, overwrite=True)

adata_query.obsm["X_scVI"] = scanvi_query_model.get_latent_representation()
adata_query.obs["predictions"] = scanvi_query_model.predict()

# Save results
adata_query.write_h5ad('/results/adata_predicted.h5ad')

# Compare accuracy
correct_predictions = np.array([int(_) for _ in adata_query.obs["cl"]]) == np.array([int(_) for _ in adata_query.obs["predictions"]])
print(np.mean(correct_predictions))
