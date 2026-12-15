# scVI integration and label transfer

Code for scVI integration and label transfer used to build the integrative
HY-EA neuronal taxonomy. This is a mirror of the Code Ocean capsule
`https://codeocean.allenneuraldynamics.org/capsule/8546569/tree` (an internal
Allen Neural Dynamics instance, not publicly reachable), included here so the
code is available alongside the rest of the HY-EA analysis. Paths such as
`/data/...` and `/results/...` are the capsule's runtime mount points on Code
Ocean.

> **scVI model of the final manuscript.** The final revision retrained scVI on 6,000
> highly variable genes, selected with dataset as the batch key by Case #1 of
> `R/final_revision/1_data_prep/Step_3_scVI_data_prep_v3.R` (input file
> `HY_EA.AIT21_F.HVG.h5ad`). That model was trained with scvi-tools 1.0.4 (Python 3.11) in the
> Code Ocean capsule "AIT21 HY-EA Integration (new)_gene_filtered", run 1928171
> (computation 6ef287ba-d16a-414e-ae35-92a9663150c6). Its training script is
> `run_scVI_AIT21.py`. The RF label transfer that follows uses `run_RF.py` (called by
> `R/final_revision/2_label_transfer_QC/Step_4_RF_label_transfer_v3.R`).
>
> **scVI model of the behavior MERFISH data.** `run_scVI_AIT21_MERFISH.py` integrates the
> behavior MERFISH cells with the reference (491 genes, technology as the batch key,
> 256 hidden units x 3 layers, 32 latent dimensions; scvi-tools 1.0.4). Its input is built by
> `R/behavior_MERFISH/prepare_data_MERFISH_scVI.R`, and the RF label transfer and mapping QC
> that follow are in `R/behavior_MERFISH/`.
>
> The other scVI scripts in this folder are earlier versions, kept for the record: `run_scVI.py`
> (input `/data/HYEA_v4/HYEA.h5ad`, batch key `batch`), and `run_scVI_pt2.py` and
> `run_scVI_hyperparameter_tuning.py` (HEAD reference data, 2,000 HVGs, no batch key).
>
> **Files moved to `third_party/`.** `HANN_utils.R`, `HANN_prepareTaxonomy.R`,
> `hmapping_util_cloud.R` and `map_knn_cloud.R` (now in `third_party/scrattch.mapping/scVI_capsule/`)
> and `markers.parquet_cloud.R` (now in `third_party/scrattch.bigcat/`) are modified copies of
> GPL-3 code from scrattch.mapping and scrattch.bigcat. They stay under GPL-3 (see
> `third_party/README.md`). The capsule scripts source them from `/code/`; to run the capsule,
> copy them back into this folder.

---

This capsule is used for a dual-purpose: it optionally updates the marker index for a given query data (or alternatively, it can use a pre-existing "query  marker index" dataset for faster runtime), then it performs the mapping process on the query data.

## How to Run
The capsule can be run in one of two different configurations:
1. (Query Data, Reference Marker Index) -> (Mapping Result, Query Marker Index)  
2. (Query Data, Query Marker Index) -> (Mapping Result)  
Note: You must have an existing Marker Index to run this capsule.

In configuration #1, the capsule requires the query data, reference marker index (as created by the [Build Reference Marker Index](https://codeocean.allenneuraldynamics.org/capsule/1732580/tree) capsule), and original reference data. Running the script will result in both the mapping result, and the query data marker index (which can be re-used in configuration #2 with other query data from the same modality).

In configuration #2, the capsule requires simply the query data, and the query marker index (created using configuration #1). The new query data does not have to be the same as was used when creating the marker index, but it must be from the same modality (contain the same set of marker genes identified in #1). In this configuration, running the script will simply result in creating the mapping result under `/results/HANN-MappingResult`.

To choose which configuration the capsule runs in, simply attach the appropriate data assets before clicking "Reproducible Run". For example, to run in configuration #1, you'd need to attach the Query Data, Reference Marker Index, and Reference Data assets.

## Input Data
See above to figure out which data assets you should attach. The datasets are documented below:

### Query Data
*Folder Name:* `HANN-QueryData`
*Contents:* `*.rda` (file can be named anything with `.rda` extension)

Example: [HANN Mapping Query Data - 20230328](https://codeocean.allenneuraldynamics.org/data-assets/c9df77c0-2778-4869-a46f-74a564c2a36c/)

### Reference Marker Index
As created by the [Build Reference Marker Index](https://codeocean.allenneuraldynamics.org/capsule/1732580/tree) capsule.
*Folder Name:* `HANN-MarkerIndex`
*Contents:*
* `nlevel4_marker_index/...`
* `nlevel4_marker_index.rda`
* `train.list.nlevel4_marker_index.rda`

Example: [HANN Mapping - Reference Marker Index - AIT17.0_mouse - 2023-04-21](https://codeocean.allenneuraldynamics.org/data-assets/bb90ab77-2da6-40ec-80ab-83ecb7d66e94/)

### Reference Data
*Folder Name:* `HANN-ReferenceData`
*Contents:*
* `comb_de_parquet/` 
* `cl.bin.rda`
* `cl.clean.rda`
* `cl.means.clean.rda`
* `pairs.parquet`
* `select.markers.short.rda`

Example: [HANN Mapping Reference Data - AIT17.0 Mouse 5200](https://codeocean.allenneuraldynamics.org/data-assets/0f5c708f-349a-4951-b29f-3110269725c5/)

### Query Marker Index
As created by configuration #1 of this capsule.
*Folder Name:* `HANN-MarkerIndex-Query`
*Contents:*
* `nlevel4_marker_index/...`
* `nlevel4_marker_index.rda`
* `train.list.nlevel4_marker_index.rda`


## Output

The output contains the following objects:

* `map.freq`
    * `cl` : all clusters a sample is mapped in N iterations of mapping with sub-sampled markers
    * `freq` : frequencies a sample is mapped to each cluster, cl
    * `dist`  : distance to cluster template centroid (mean marker gene count)
    * `path.cor` : correlation of markers along the path of the hierarchy to the terminal node(cluster), in hierarchical mapping
* `best.map.df`
    * `best.cl`  : the cluster a sample is mapped with highest freq in map.freq
    * `prob`     : probablity of a sample being mapped to best.cl cluster out of  N iterations
    * `avg.dist` : distance to the template cluster mean
    * `avg.path.cor` : correlation of markers along the path of the hierarchy to the terminal node(cluster), in hierarchical mapping
    * `avg.cor`  : correlation to template cluster mean
    * `cor.zscore` : z-normalized value of over avg.cor
* `cl.df` : taxonomy cluster annotation matched by "cl" (mapped[["best.map.df"]]$best.cl)


