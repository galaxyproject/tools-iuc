# PyBANKSY

Galaxy tool suite for [PyBANKSY](https://github.com/prabhakarlab/Banksy_py), a spatial clustering algorithm that unifies cell typing (`lambda ~ 0.2`) and tissue domain segmentation (`lambda ~ 0.8`) on `AnnData` (`.h5ad`) datasets.

## Tools

### 1. PyBANKSY (`pybanksy_cluster.xml`)

| Method | Description |
| --- | --- |
| `run_banksy` | Full BANKSY pipeline: spatial neighbor graph, neighbor-augmented matrix (with optional AGF & non-spatial baseline), PCA/UMAP, and shared-NN Leiden clustering across one or more `lambda`, `pca_dims`, and `resolutions` (or `max_labels` target search). |
| `generate_matrix` | Constructs the spatial graph and neighbor-augmented BANKSY feature matrix (`AnnData`) with optional PCA (`obsm['X_pca']`) for modular downstream workflows. |
| `leiden_partition` | Runs BANKSY's Giotto-style shared-NN Leiden clustering on any pre-computed `adata.obsm` embedding (e.g. `X_pca`, `X_pca_harmony`, `X_pca_banksy`). |
| `refine_clusters` | Smooths spatial cluster labels by spatial neighborhood majority voting (`once`, `num_iter`, or `auto`), optionally per sample. |

### 2. PyBANKSY Plot (`pybanksy_plot.xml`)

Supports `PNG`, `PDF`, and `SVG` outputs:

| Plot Type | Description |
| --- | --- |
| `plot_results` | Full BANKSY summary figure (spatial map, UMAP, PCA 1/2 & 2/3, inter-cluster connections) or spatial cluster scatter plot. |
| `plot_labels_separately` | Per-cluster spatial highlight grid (with optional side-by-side UMAP/embedding). |
| `plot_connections` | Inter-cluster spatial connectivity diagram (triangles or heatmap). |
| `plot_graph_weights` | Spatial neighbor graph edges weighted by distance decay. |
| `plot_edge_histograms` | Histograms of spatial neighbor distances and edge weights. |
| `compare_clusters` | Side-by-side spatial comparison of two cluster columns (e.g. spatial vs. non-spatial or raw vs. refined) with optional ARI. |

## Typical Galaxy Workflows

1. **Single-sample cell typing or domain segmentation:**
   `Scanpy Filter / Normalize` -> `PyBANKSY (run_banksy)` -> *(optional)* `PyBANKSY (refine_clusters)` -> `PyBANKSY Plot` / `Scanpy Inspect (rank_genes_groups)` / `Squidpy`.
2. **Multi-sample integration with Harmony:**
   `AnnData Manipulate (concat)` -> `PyBANKSY (generate_matrix, stagger by sample, run PCA)` -> `Scanpy Remove Confounders (harmony_integrate)` -> `PyBANKSY (leiden_partition, use_rep='X_pca_harmony')` -> *(optional)* `PyBANKSY (refine_clusters, sample_key='sample')` -> `PyBANKSY Plot`.

## Citation

Singhal, V., Chou, N., Lee, J. et al. BANKSY unifies cell typing and tissue domain segmentation for scalable spatial omics data analysis. *Nature Genetics* 56, 431–441 (2024). https://doi.org/10.1038/s41588-024-01664-3
