# ELIXIR-SCO Spatial Omics Course vs. `tools-iuc` Gap Analysis

Comparison of all **10 notebooks** in `ELIXIR-SCO-spatial-omics/all_notebooks` against currently wrapped tools in `tools-iuc/tools`.

> Note: Day 3 Practical 5 exists outside `all_notebooks/` as R/Quarto `.qmd` files and is not included here.

---

## 1. Notebook-by-Notebook Coverage Summary

| Notebook | Main Topics / Libraries | Coverage in `tools-iuc` |
|---|---|---|
| `day1_p0_data_formats_spatialdata.ipynb` | `spatialdata`, `spatialdata_io` (Visium, Visium HD, Xenium), `spatialdata_plot`, `bounding_box_query`, `set_zero_in_cmap_to_transparent` | **Fully covered** (`tools/spatialdata/spatialdata_io.xml`, `spatialdata_operation.xml`, `spatialdata_plot.xml`) |
| `day1_p1_qc_normalization.ipynb` | Xenium QC, spatial plots, filtering, lognorm, `normalize_pearson_residuals`, cell-area norm, custom false-positive background subtraction (5% cluster-mean & KDE `diptest`) | **Mostly covered** — spatial plotting covered by `spatialdata_plot.xml`; missing `normalize_pearson_residuals`, cell-area norm, `layer ↔ X` swap, and principled background denoising |
| `day1_p1_segmentation_cellpose.ipynb` | `cellpose` on Xenium OME-TIFF ROI, transcript-to-cell aggregation, Jaccard/Dice mask comparison | **Covered by better tools** (`tools/sopa/` + `tools/proseg/`); only Jaccard/Dice mask benchmarking is missing |
| `day1_p1_segmentation_sainsc.ipynb` | Segmentation-free pixel-level cell typing with `sainsc` (KDE, local maxima, signature assignment) | **Missing** (`sainsc` not wrapped; no segmentation-free tool in `tools-iuc`) |
| `day2_p2_QC_Sequence_based_Visium_.ipynb` | Visium & Visium HD QC, `calculate_qc_metrics`, `normalize_pearson_residuals`, HVG, PCA/Leiden/UMAP, `rasterize_bins`, `datashader`, spatial plots | **Mostly covered** — spatial plotting covered by `spatialdata_plot.xml`; missing `normalize_pearson_residuals` |
| `day2_p3_integration_sc.ipynb` | Spatial gene imputation (`SpaGE`, `Tangram`) & cell-type deconvolution (`cell2location`) | **Partially covered** — `SpaGE` & `Tangram` imputation covered via `tools/tissue/tissue.xml`; `cell2location` & standalone Tangram cell-type mapping missing (R alternative: `tools/spacexr/spacexr_rctd.xml`) |
| `day3_p4_adata_loading_and_annotation.ipynb` | Multi-sample Xenium loading, `concat`, Leiden/UMAP, dotplot, marker ranking, cluster-to-cell-type mapping | **Covered** (minor gap: many-to-one cluster label mapping in `anndata_manipulate.xml`) |
| `day3_p4_niche_domain.ipynb` | Squidpy spatial graphs; `scvi-tools` (`SCVI`); **CellCharter** (domains + `ClusterAutoK` + shape metrics); **BANKSY** | **Major gap** — Squidpy graphs covered & spatial plotting covered by `spatialdata_plot.xml`, but `scvi-tools`, **CellCharter**, and **BANKSY** are all missing |
| `day4_p6_ccc.ipynb` & `day4_p6_ccc_sol.ipynb` | LIANA+ (`cellphonedb`, `tileplot`), Squidpy Moran's I SVG filtering, **`decoupler`** (`get_progeny`, `run_mlm`), LIANA+ **MISTy** (`genericMistyData` with `intra` + `extra`) | **Mostly covered, but blocked on MISTy cross-view** — `decoupler` is missing, and `tools/liana/misty.xml` is missing the `extra` AnnData input |

---

## 2. Missing Tools (New Wrappers) — Prioritized

### Priority 1 (High — Core Missing Pillars of Spatial Omics in `tools-iuc`)

1. **Spatial Domain Detection: `cellcharter` and/or `banksy`** *(currently no spatial domain detection tool exists in `tools-iuc`)*
   - **Used in:** `day3_p4_niche_domain.ipynb`
   - **Functions:**
     - **CellCharter:** `cc.gr.aggregate_neighbors`, `cc.tl.Cluster`, `cc.tl.ClusterAutoK`, `cc.pl.autok_stability`, `cc.gr.enrichment`, `cc.pl.enrichment`, `cc.gr.connected_components`, `cc.tl.boundaries`, `cc.tl.curl`, `cc.tl.linearity`
     - **BANKSY:** `initialize_banksy`, `generate_banksy_matrix`, `pca_umap`, `run_Leiden_partition`, `plot_results`
   - **Why P1:** Spatial domain/niche segmentation is a core step across Visium, Visium HD, Xenium, MERFISH, and CosMx workflows and is completely absent from `tools-iuc`. **CellCharter** integrates natively with `AnnData`/`Squidpy`, supports multi-sample joint domains + automatic `K` selection + morphological shape metrics (`curl`, `linearity`), and accepts PCA/Harmony or `X_scVI`; **BANKSY** is fast, CPU-only, and handles both spatially-aware cell typing ($\lambda \approx 0.2$) and spatial domain segmentation ($\lambda \approx 0.8$).

2. **`decoupler` (`decoupler-py`) — Pathway & TF Activity Inference (and Pseudobulk)**
   - **Used in:** `day4_p6_ccc.ipynb` (`dc.get_progeny`, `dc.run_mlm`)
   - **Why P1:** Directly needed to compute per-cell/spot pathway and TF activity matrices (`obsm['mlm_estimate']`) that feed into `liana_utils` (`obsm_to_adata`) → `liana_misty`. Notably, `tools/scanpy/scanpy_inspect.xml` already recommends using `decoupler` for pseudo-bulk DE in its help text, yet `decoupler` is not yet in `tools-iuc`. Should support cached/data-manager resources (PROGENy, CollecTRI) and custom tabular networks.

3. **`scvi-tools` (`SCVI`, plus spatial/annotation models `SCANVI`, `DestVI`, `ResolVI`)**
   - **Used in:** `day3_p4_niche_domain.ipynb` (`scvi.model.SCVI.setup_anndata`, `SCVI`, `train`, `get_latent_representation`)
   - **Why P1 (especially for GPU-enabled Galaxy instances):** Foundational scverse deep-learning framework for multi-sample integration, label transfer (`scANVI`), spatial deconvolution (`DestVI`), and spatial background/spillover denoising (`ResolVI`). *(On CPU-only instances, Harmony in `scanpy_remove_confounders.xml` can serve as a lightweight substitute for generating embeddings prior to CellCharter.)*

### Priority 2 (Medium — Important Spatial Workflows with Partial Alternatives)

4. **`cell2location` (and/or standalone `tangram-sc`) — Python/AnnData Spatial Cell-Type Deconvolution**
   - **Used in:** `day2_p3_integration_sc.ipynb` (`c2l.utils.filtering.filter_genes`, `RegressionModel`, `Cell2location`, `export_posterior`; `tg.pp_adatas`, `tg.map_cells_to_space`, `tg.project_genes`)
   - **Why P2:** `tools-iuc` already has `tools/spacexr/spacexr_rctd.xml` (RCTD) for deconvolution and `tools/tissue/tissue.xml` for SpaGE/Tangram gene imputation. However, `cell2location` is the primary scverse/AnnData deconvolution standard (and `spacexr_rctd` currently requires 4 tabular TSVs instead of `h5ad`). Because `cell2location` requires GPUs for practical runtimes, **adding `h5ad` support to `spacexr_rctd`** + wrapping **`tangram-sc`** (including `project_cell_annotations`) or **`cell2location`** (for GPU queues) is recommended.

5. **`sainsc` (or `FICTURE`) — Segmentation-Free Pixel-Level Cell-Type Mapping**
   - **Used in:** `day1_p1_segmentation_sainsc.ipynb` (`read_Xenium`, `gaussian_kernel`, `calculate_total_mRNA_KDE`, `filter_background`, `find_local_maxima`, `load_local_maxima`, `celltype_signatures`, `assign_celltype`, `plot_celltype_map`)
   - **Why P2:** Valuable for subcellular imaging ST (Xenium, CosMx, Stereo-seq) and Visium HD 2 µm where cell boundaries are unreliable; no segmentation-free tool currently exists in `tools-iuc`.

### Priority 3 (Low — Educational / Ad-Hoc Steps, Do Not Wrap As-Is)

6. **Custom false-positive background subtraction (`tenx_method_nb_helper_functions.py` / `diptest`)** — Ad-hoc course heuristic (`day1_p1_qc_normalization.ipynb`). Do not wrap; use principled tools (see Section 4).
7. **Mask segmentation comparison metrics (Jaccard / Dice via `rasterio`/`shapely`/`skimage`)** — Educational benchmarking step in `day1_p1_segmentation_cellpose.ipynb`.

---

## 3. Missing Functions in Existing `tools-iuc` Tools — Prioritized (Quick Wins)

| Priority | Existing Tool | Missing Function / Parameter | Used In |
|---|---|---|---|
| **P1** | `tools/liana/misty.xml` | **Optional `extra` AnnData input** in `genericMistyData` (currently `extra_use_raw` & `extra_layer` exist, but the `extra` dataset parameter itself is missing — blocking cross-modality MISTy such as `cell_types` vs. `PROGENy`) + **`k_cv`** parameter | `day4_p6_ccc` |
| **P1** | `tools/scanpy/scanpy_normalize.xml` | **`sc.experimental.pp.normalize_pearson_residuals`** (Python/Scanpy equivalent of SCTransform) | `day1_p1_qc_norm`, `day2_p2_Visium` |
| **P2** | `tools/anndata/anndata_manipulate.xml` | 1) **Many-to-one category mapping** (`obs[col].map(dict)` — `rename_categories` errors when merging multiple clusters like `1, 8, 9 → Excitatory neurons`); 2) **Swap/promote `layer ↔ X`** (`layer_to_X` / `X_to_layer` in-place); 3) **Build `obsm['spatial']` from `obs` x/y columns**; 4) **Set `var_names` from a `var` column** (`var.set_index`); 5) **One-hot encode an `obs` column to `AnnData`** (for MISTy `intra=adata_ct`) | `day1_p1_qc_norm`, `day2_p3_integration`, `day3_p4_annotation`, `day4_p6_ccc` |
| **P2** | `tools/squidpy/squidpy_graph.xml` | **Export `moranI` / `gearyC` / `sepal` results as tabular TSV** (currently only stored inside `adata.uns`, so users cannot easily filter `var` by `moranI['I'] > 0.2` via `scanpy_filter.xml`) | `day4_p6_ccc` |
| **P2** | `tools/spacexr/spacexr_rctd.xml` | **Accept `h5ad` inputs directly** (currently requires 4 tabular TSVs, breaking scverse workflow interoperability) | `day2_p3_integration` |
| **P3** | `tools/scanpy/scanpy_plot.xml` | Generic **`sc.pl.embedding`** supporting arbitrary `obsm` basis keys (currently `pl.scatter` `basis` is hardcoded to `pca/tsne/umap/diffmap/draw_graph_fr`) | `day1_p1_qc_norm` |
| **P3** | `tools/scanpy/scanpy_normalize.xml` / `scanpy_inspect.xml` | Cell-area normalization (`X / obs['cell_area']`) and Freeman-Tukey variance-stabilizing transform (`sqrt(X) + sqrt(X + 1)`) | `day1_p1_qc_norm`, `day4_p6_ccc` |
| **P3** | `tools/liana/plot.xml` | Diverging color scale (`midpoint=0`) option in `pl.interactions` for signed `LinearModel` MISTy importances | `day4_p6_ccc` |

---

## 4. Steps Already Covered by a Better (or Alternative) Tool

### A. Already Available in `tools-iuc`

| Notebook Step / Tool | Better Tool Already in `tools-iuc` | Why It's Better |
|---|---|---|
| `sc.pl.spatial` / `sq.pl.spatial_scatter` (`day1_p1`, `day2_p2`, `day2_p3`, `day3_p4`, `day4_p6`) | **`tools/spatialdata/spatialdata_plot.xml`** (paired with `spatialdata_io.xml` `from_legacy_anndata` / `spatialdata_operation.xml` `import_table`) | Both `sc.pl.spatial` and `sq.pl.spatial_scatter` are deprecated in favor of `spatialdata-plot`, which is already comprehensively wrapped (images, shapes, labels, points, `datashader`, `set_zero_in_cmap_to_transparent`, coordinate systems). |
| Manual Cellpose ROI slicing + transcript pivot (`day1_p1_segmentation_cellpose.ipynb`) | **`tools/sopa/`** (`sopa_patchify`, `sopa_segmentation` with `cellpose`/`stardist`/`baysor`/`comseg`/`proseg`, `sopa_resolve`, `sopa_aggregate`, `sopa_report`) + **`tools/proseg/proseg.xml`** | Scales to full whole-slide OME-TIFFs via patchifying & boundary resolution, natively reads/writes `SpatialData`, supports both staining and transcript-based segmentation, and generates an HTML QC report (`sopa_report.xml`). `tools/biapy/biapy.xml` also covers general DL bioimage segmentation. |
| Standalone **SpaGE** & **Tangram** gene imputation (`day2_p3_integration_sc.ipynb`) | **`tools/tissue/tissue.xml`** + **`tools/tissue/tissue_downstream.xml`** | Wraps **SpaGE**, **Tangram**, and **Harmony-kNN** internally *and* adds conformal prediction intervals / calibrated uncertainty + uncertainty-aware DE testing & SpatialDE. Strictly supersedes standalone SpaGE. |
| Running non-spatial **CellPhoneDB** on spatial subsets (`day4_p6_ccc.ipynb`) | **`tools/liana/liana_methods.xml` (`bivariate`)** & **`tools/liana/misty.xml`** | `liana_methods` already wraps LIANA+'s spatially-weighted **bivariate local metrics** (local Moran's R, cosine, Jaccard), directly incorporating spatial coordinates rather than discarding them like CellPhoneDB. |
| Manual marker-based cluster annotation (`day3_p4_adata_loading_and_annotation.ipynb`) | **`tools/celltypist/celltypist.xml`** + **`tools/cosg/cosg.xml`** | Automated reference-based cell-type annotation (CellTypist) and faster, more specific marker gene selection (COSG). |
| **SCTransform / Pearson residuals** (`day1_p1`, `day2_p2`) | **`tools/seurat/normalize_select_features_scale.xml`** (`SCTransform`) | Already available in R/Seurat, though adding `sc.experimental.pp.normalize_pearson_residuals` to `scanpy_normalize.xml` avoids `h5ad ↔ Seurat` conversions. |
| **cell2location** deconvolution (`day2_p3_integration_sc.ipynb`) | **`tools/spacexr/spacexr_rctd.xml`** (RCTD) + `spacexr_cside.xml` | Top-performing deconvolution method in benchmarks and much faster on CPU than `cell2location`; main limitation is tabular-only input rather than `h5ad`. |
| **scVI** latent embedding prior to CellCharter (`day3_p4_niche_domain.ipynb`) | **`tools/scanpy/scanpy_remove_confounders.xml`** (`Harmony`, `BBKNN`, `Scanorama`) | Fast CPU-friendly multi-sample integration (`X_pca_harmony`) usable as input to spatial domain tools when GPUs are unavailable (though `scvi-tools` remains superior for complex batch effects and generative modeling). |

### B. Better External Tools to Consider Instead of Notebook-Specific Methods

- **Instead of ad-hoc false-positive background subtraction (`day1_p1_qc_normalization.ipynb`):**
  - **`tools/proseg/proseg.xml`** (already in `tools-iuc`) mitigates segmentation-induced transcript spillover directly during segmentation.
  - For post-segmentation spatial decontamination/QC: **`ovrlpy`** (vertical transcript-overlap QC) or **`ResolVI`** (part of `scvi-tools`, Bayesian background/diffusion denoising) are principled alternatives.
- **Spatial Domain Detection (`CellCharter` vs. `BANKSY`):**
  - Both are state-of-the-art and complementary. Wrap **CellCharter** first for native scverse (`SpatialData`/`Squidpy`/`AnnData`) multi-sample domains + shape metrics, and **BANKSY** as the fast CPU-only option for single/multi-sample domain & cell-type clustering.
- **Segmentation-Free Analysis (`SAINSC` vs. `FICTURE`):**
  - **SAINSC** is lightweight and AnnData-native; **FICTURE** is a strong alternative for ultra-high-resolution pixel-level factor inference (e.g., Visium HD 2 µm / Stereo-seq).
- **Spatial CCC (`CellPhoneDB` / `MISTy` vs. `COMMOT`):**
  - Fixing `extra` in `liana_misty` + adding `decoupler` yields a modern spatial CCC stack (LIANA+ bivariate + MISTy); **COMMOT** (optimal transport spatial CCC) is the main future complement.

---

## 5. Recommended Implementation Roadmap

### Graphical Roadmap

```mermaid
flowchart LR
    subgraph P1["Phase 1: Quick Wins in Existing Tools"]
        direction TB
        W1["liana/misty.xml: add extra AnnData + k_cv"]
        W2["scanpy_normalize.xml: add normalize_pearson_residuals"]
        W3["squidpy_graph.xml: export moranI / gearyC TSV"]
        W4["anndata_manipulate.xml: category map, layer-X swap, obs to spatial, one-hot"]
    end

    subgraph P2["Phase 2: Core Missing Suites (P1)"]
        direction TB
        N1["decoupler: PROGENy, CollecTRI, MLM/ULM, pseudobulk"]
        N2["cellcharter: multi-sample spatial domains + shape metrics"]
        N3["banksy: fast CPU spatial clustering + domains"]
    end

    subgraph P3["Phase 3: GPU & Specialized Wave (P1-P2)"]
        direction TB
        G1["scvi-tools: SCVI, scANVI, DestVI, ResolVI"]
        G2["Deconvolution: spacexr_rctd h5ad + cell2location / tangram-sc"]
        G3["Segmentation-free: sainsc / FICTURE"]
    end

    W4 --> W1
    N1 --> W1
    W2 --> N2
    W2 --> N3
    G1 --> N2

    classDef quickwin fill:#fff3cd,stroke:#d39e00,color:#000
    classDef core fill:#f8d7da,stroke:#c82333,color:#000
    classDef wave3 fill:#d1ecf1,stroke:#0c5460,color:#000

    class W1,W2,W3,W4 quickwin
    class N1,N2,N3 core
    class G1,G2,G3 wave3
```

### End-to-End Spatial Omics Pipeline Coverage

```mermaid
flowchart LR
    A["1. IO & Formats: spatialdata_io"] --> B["2. Segmentation: sopa + proseg"]
    B --> C["3. QC & Norm: scanpy + pearson residuals"]
    C --> D["4. Annotation & Imputation: celltypist + tissue + rctd"]
    D --> E["5. Spatial Domains: cellcharter / banksy"]
    D --> F["6. Spatial Graphs & SVGs: squidpy_graph"]
    C --> G["7. Pathway / TF Activity: decoupler"]
    E --> H["8. Spatial CCC: liana_methods + liana_misty"]
    F --> H
    G --> H
    H --> I["9. Visualization: spatialdata_plot + liana_plot + squidpy_plot"]

    classDef covered fill:#d4edda,stroke:#28a745,color:#000
    classDef partial fill:#fff3cd,stroke:#d39e00,color:#000
    classDef missing fill:#f8d7da,stroke:#c82333,color:#000

    class A,B,I covered
    class C,D,F,H partial
    class E,G missing
```

> Legend: **Green** = covered in `tools-iuc` | **Yellow** = mostly covered (quick-win update needed) | **Red** = missing tool suite (P1).

### Step-by-Step Summary

1. **Phase 1 — Quick Wins in Existing Tools (Highest ROI):**
   - Add `extra` AnnData input + `k_cv` to `tools/liana/misty.xml`.
   - Add `sc.experimental.pp.normalize_pearson_residuals` to `tools/scanpy/scanpy_normalize.xml`.
   - Export `moranI`/`gearyC` TSV from `tools/squidpy/squidpy_graph.xml`.
   - Add many-to-one category mapping, `layer ↔ X`, `obs → obsm['spatial']`, `var.set_index`, and one-hot `obs → AnnData` helpers to `tools/anndata/anndata_manipulate.xml`.
2. **Phase 2 — Highest-Priority New Tool Suites:**
   - **Wrap `decoupler`** (pathway/TF activities for MISTy + pseudobulk DE).
   - **Wrap `cellcharter` (and/or `banksy`)** (fills the empty spatial-domain-detection pillar).
3. **Phase 3 — Next Wave (GPU / Specialized):**
   - **Wrap `scvi-tools`** (`SCVI`, `SCANVI`, `DestVI`, `ResolVI`).
   - **Add `h5ad` support to `tools/spacexr/spacexr_rctd.xml`** and/or wrap **`cell2location`** / standalone **`tangram-sc`**.
   - **Wrap `sainsc`** (for segmentation-free spatial workflows).
