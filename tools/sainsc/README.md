# Sainsc

Galaxy tool suite for [Sainsc](https://github.com/HiDiHlabs/sainsc) (*Segmentation-free Analysis of In Situ Capture data*), a Rust-accelerated Python package for subcellular spatial transcriptomics analysis across Stereo-seq, 10x Genomics Xenium, Atera, VisiumHD, Vizgen MERSCOPE, and custom transcript tables.

Instead of Python pickle files, the Galaxy suite passes `LazyKDE` state safely between tools using standard compressed HDF5 (`.h5`) files and exports cell-proxy / binned expression matrices as `AnnData` (`.h5ad`) files compatible with Scanpy, Squidpy, and AnnData tools.

## Workflow Flowchart

```mermaid
flowchart TD
    A["Spatial Transcriptomics Input<br/>(Stereo-seq, Xenium, Atera, MERSCOPE, VisiumHD, TSV/CSV/Parquet)"] --> B["1. Sainsc IO<br/>(read_* / from_dataframe)"]
    B --> C["2. Sainsc Preprocess<br/>(Optional: ROI crop / mask / gene filter)"]
    C --> D["3. Sainsc Preprocess<br/>(Kernel setup + total mRNA KDE + filter_background)"]
    D --> P1["Sainsc Plot<br/>(plot_KDE / plot_KDE_histogram)"]

    %% Branch 1: Label transfer from known reference
    R["Reference AnnData (.h5ad)<br/>(scRNA-seq or binned spatial)"] --> S1["Sainsc Cell Typing<br/>(celltype_signatures)"]
    S1 --> E["4. Sainsc Cell Typing<br/>(assign_celltype)"]
    D --> E

    %% Branch 2: De novo cell typing via local maxima
    D --> M1["Sainsc Cell Typing<br/>(find_local_maxima -> load_local_maxima)"]
    M1 --> SC["Scanpy / Squidpy<br/>(Normalize, SVGs, PCA, Leiden)"]
    SC --> S2["Sainsc Cell Typing<br/>(celltype_signatures)"]
    S2 --> E

    E --> F["Optional: Sainsc Preprocess<br/>(Cell-type-specific filter_background)"]
    F --> P2["5. Sainsc Plot<br/>(plot_celltype_map / cosine / assignment score)"]
    E --> P2
```

## Tools in the Suite

### 1. Sainsc IO (`sainsc_io.xml`)

| Method | Input | Output | Description |
| --- | --- | --- | --- |
| `read_StereoSeq` | Stereo-seq GEM (`.tsv`/`.tsv.gz`) | `LazyKDE` (`.h5`) | Reads Stereo-seq bead-level counts and chip resolution. |
| `read_StereoSeq_bins` | Stereo-seq GEM (`.tsv`/`.tsv.gz`) | `AnnData` (`.h5ad`) | Aggregates GEM counts into square bins (`bin_size x bin_size`). |
| `read_Xenium` | Xenium transcripts (`.parquet`/`.csv`/`.csv.gz`) | `LazyKDE` (`.h5`) | Bins Xenium transcripts (`binsize` in µm) and removes control probes. |
| `read_Atera` | Atera transcripts (`.parquet`) | `LazyKDE` (`.h5`) | Bins Atera transcripts and removes control probes. |
| `read_MERSCOPE` | MERSCOPE transcripts (`.csv`/`.parquet`) | `LazyKDE` (`.h5`) | Bins MERSCOPE transcripts and removes blank genes. |
| `read_VisiumHD` | VisiumHD 2 µm `.h5` + `tissue_positions.parquet` | `LazyKDE` (`.h5`) | Reads 2 µm VisiumHD gene expression counts. |
| `from_dataframe` | Custom TSV / CSV / Parquet | `LazyKDE` (`.h5`) | Loads any transcript table with gene and X/Y coordinate columns. |

### 2. Sainsc Preprocess (`sainsc_preprocess.xml`)

| Method | Output | Description |
| --- | --- | --- |
| `kde` | `LazyKDE` (`.h5`) | Sets a Gaussian or Epanechnikov kernel, computes `total_mRNA_KDE`, and optionally filters background. |
| `roi_and_filter` | `LazyKDE` (`.h5`), optional `total_mRNA` PNG | Crops coordinates, applies a binary ROI mask image, filters genes by count/list, and computes `total_mRNA`. |
| `filter_background` | `LazyKDE` (`.h5`) | Defines background pixels using global or cell-type-specific KDE thresholds (plus optional cosine similarity / assignment score cutoffs). |
| `gene_counts` | Tabular TSV | Exports per-gene total count summary (`gene`, `count`). |

### 3. Sainsc Cell Typing (`sainsc_celltype.xml`)

| Method | Input | Output | Description |
| --- | --- | --- | --- |
| `celltype_signatures` | `AnnData` (`.h5ad`) | Signatures TSV (+ optional colors TSV) | Computes mean gene expression signatures per cluster/cell type (with optional HVG/gene subsetting). |
| `assign_celltype` | `LazyKDE` (`.h5`) + Signatures TSV | `LazyKDE` (`.h5`) | Assigns pixel-level cell types, cosine similarity, and assignment scores. |
| `find_local_maxima` | `LazyKDE` (`.h5`) | `LazyKDE` (`.h5`) (+ optional coords TSV) | Detects local KDE peaks as cell proxies. |
| `load_local_maxima` | `LazyKDE` (`.h5`) | `AnnData` (`.h5ad`) | Evaluates gene KDE at local maxima and exports an `AnnData` object for Scanpy/Squidpy. |

### 4. Sainsc Plot (`sainsc_plot.xml`)

Supports `PNG`, `PDF`, and `SVG` outputs:

| Plot Type | Description |
| --- | --- |
| `plot_celltype_map` | Spatial cell-type map (supports Seaborn palettes, TSV color tables, or inline `CellType:color` pairs). |
| `plot_KDE` | 2D KDE map of total mRNA or a single gene. |
| `plot_KDE_histogram` | Histogram of KDE values to help select a background threshold. |
| `plot_genecount` | 2D raw count map of total mRNA or a single gene. |
| `plot_genecount_histogram` | Log-scale histogram of counts per gene. |
| `plot_local_maxima` | Detected local maxima overlaid on the KDE map. |
| `plot_cosine_similarity` | Pixel-level cosine similarity map. |
| `plot_assignment_score` | Pixel-level assignment score map. |

## How to Use Sainsc in Galaxy

### Path A: Label Transfer (Known Cell-Type Signatures)
1. **Load data**: Run **Sainsc IO** (`read_StereoSeq`, `read_Xenium`, `read_VisiumHD`, etc.) to create a `LazyKDE` `.h5` dataset.
2. **Optional ROI & gene filtering**: Run **Sainsc Preprocess (`roi_and_filter`)** to crop or mask the tissue region and drop unexpressed genes.
3. **Compute KDE**: Run **Sainsc Preprocess (`kde`)** (e.g., Gaussian kernel with `bw=4`, `unit=um`).
4. **Choose background threshold**: Run **Sainsc Plot (`plot_KDE_histogram`)**, then apply a threshold with **Sainsc Preprocess (`filter_background`)**.
5. **Prepare signatures**: Use an existing signatures TSV (genes in column 1, cell types as columns) or compute one from a reference `AnnData` (scRNA-seq or 16 µm binned VisiumHD) using **Sainsc Cell Typing (`celltype_signatures`)**.
6. **Assign cell types**: Run **Sainsc Cell Typing (`assign_celltype`)** (enable `log=True` if signatures came from log-normalized data).
7. **Visualize**: Run **Sainsc Plot (`plot_celltype_map`, `plot_assignment_score`, `plot_cosine_similarity`)**.

### Path B: *De Novo* Cell Typing (Without External Reference)
1. Follow steps 1–4 above to load data, compute KDE, and filter background.
2. **Extract cell proxies**: Run **Sainsc Cell Typing (`find_local_maxima`)** followed by **Sainsc Cell Typing (`load_local_maxima`)** to export an `AnnData` `.h5ad`.
3. **Cluster in Scanpy / Squidpy**: Normalize, log-transform, optionally detect spatially variable genes (`sq.gr.spatial_autocorr`), run PCA, neighbors, UMAP, and Leiden clustering.
4. **Build signatures & project back to pixels**: Run **Sainsc Cell Typing (`celltype_signatures`)** on the clustered `AnnData`, then run **Sainsc Cell Typing (`assign_celltype`, `log=True`)** on the `LazyKDE` `.h5`.
5. **Refine & visualize**: Optionally run cell-type-specific background filtering in **Sainsc Preprocess (`filter_background` → `celltype_median`)** and plot with **Sainsc Plot**.

### AnnData Compatibility (`compat`)
Tools writing `.h5ad` outputs (`Sainsc IO: read_StereoSeq_bins` and `Sainsc Cell Typing: load_local_maxima`) pin `anndata` `0.14.0` and expose the `compat` parameter:
- `0.13` *(default)*: broad compatibility with downstream Galaxy tools.
- `0.14`: enables AnnData 0.14 indexed keys (allowing `/` or `:` in column/mapping names) and accessor encoding.

## Citation

Müller-Bötticher, N., Tiesmeyer, S., Eils, R., & Ishaque, N. Sainsc: A Computational Tool for Segmentation-Free Analysis of In Situ Capture Data. *Small Methods* 9(5), 2401123 (2025). https://doi.org/10.1002/smtd.202401123
