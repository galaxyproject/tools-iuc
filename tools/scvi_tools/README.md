# scvi-tools Galaxy Suite

Deep probabilistic models for single-cell and spatial omics analysis built on `scvi-tools` (`1.5.3`), `anndata` (`0.14.0`), and `scanpy` (`1.13.0`).

## Tools in Suite

1. **scvi-tools Integrate (`scvi_integrate.xml`)**

    | Model | Description | Key Outputs |
    | --- | --- | --- |
    | `SCVI` | Unsupervised single-cell RNA-seq batch integration, library-size normalization, and Bayesian differential expression | `obsm['X_scVI']`, optional `layers['scvi_normalized']`, optional DE TSV, optional training-loss TSV/plot (`png`/`pdf`/`svg`) |
    | `SCANVI` | Semi-supervised integration, cell-type annotation (optionally pretrained from `SCVI` in the same job), and scArches query projection (`load_query_data`) | `obsm['X_scANVI']`, `obs['scANVI_pred']`, `obsm['scANVI_probabilities']`, optional annotated query `h5ad` and predictions TSV |

2. **scvi-tools Spatial (`scvi_spatial.xml`)**

    | Model | Description | Key Outputs |
    | --- | --- | --- |
    | `DestVI` | Multi-resolution spot deconvolution (`CondSCVI` on scRNA-seq reference + `DestVI.from_rna_model` on spatial `h5ad` in one job) | `obsm['proportions']`, optional `obsm['{cell_type}_gamma']`, proportions TSV, optional training-loss TSV/plot |
    | `RESOLVI` | Single-cell spatial transcriptomics background and neighbor diffusion spillover denoising (`scvi.external.RESOLVI`) | `obsm['X_resolVI']`, `layers['resolvi_denoised']`, `obs['true_proportion']`, `obs['diffusion_proportion']`, `obs['background_proportion']`, optional semi-supervised predictions |

## Workflow Connections in Galaxy

- **Upstream preprocessing:** Import count matrices with `anndata_import` or `spatialdata_io` and perform QC/HVG selection in `scanpy` (`scanpy_filter`, `scanpy_inspect`), retaining raw integer UMI counts in `adata.X` or `adata.layers['counts']`.
- **Single-cell integration & annotation:** Run `scvi_integrate` (`SCVI` or `SCANVI`), then pass `obsm['X_scVI']` / `obsm['X_scANVI']` directly to `scanpy_inspect` (`pp.neighbors` with `use_rep='X_scVI'`), `scanpy_cluster_reduce_dimension` (`tl.leiden`, `tl.umap`), and `scanpy_plot`.
- **Spatial omics:** Combine `scvi_integrate`-annotated single-cell references with spatial `.h5ad` datasets in `scvi_spatial` (`DestVI`) for spot deconvolution, or denoise imaging-based spatial transcriptomics counts with `scvi_spatial` (`RESOLVI`) prior to spatial graph analysis in `squidpy` (`squidpy_graph`, `squidpy_plot`).
- **Safe formats & AnnData 0.14 compatibility:** Training and inference execute within a single job without exporting unsafe `.pt`/`.pkl` model checkpoints. All `.h5ad` outputs support `compat='0.13'` (default) and `compat='0.14'` (indexed HDF5 keys for arbitrary labels containing `/` or `:`).

<!-- TODO: Future expansion: add TOTALVI (CITE-seq h5mu/h5ad), PEAKVI (scATAC-seq), MULTIVI (paired/unpaired multiome), SOLO (doublet detection), scvi.external.Tangram, SCVIVA / scviva-tools (DestVI & RESOLVI move to scviva-tools in scvi-tools >= 1.6), pickle-free cross-job model persistence via safetensors (state_dict) + JSON metadata (init_params_, var_names, setup_args) to reuse pretrained SCVI/SCANVI/CondSCVI weights without retraining, and optional GPU acceleration (accelerator="auto"). -->
