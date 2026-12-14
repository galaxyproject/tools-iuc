# Squidpy Galaxy Tool Suite Changelog

## 1.8.4+galaxy0

### Changes
- **Squidpy `1.8.4` & AnnData `0.14.0`:**
  - Migrated `spatial_neighbors` in `squidpy_graph.xml` from deprecated `sq.gr.spatial_neighbors` to explicit builders (`spatial_neighbors_grid`, `spatial_neighbors_knn`, `spatial_neighbors_radius`, `spatial_neighbors_delaunay`) and added `n_jobs`.
  - Added COZI normalization options (`normalization`, `min_cell_count`, `handle_nan`) to `gr.nhood_enrichment` and added `pl.nhood_enrichment_dotplot` to `squidpy_plot.xml`.
  - Added spatial niche detection methods (`gr.calculate_niche_neighborhood`, `gr.calculate_niche_utag`, `gr.calculate_niche_cellcharter`, `gr.calculate_niche_spatialleiden`) to `squidpy_graph.xml` (requires `squidpy[leiden]`: `igraph`, `leidenalg`, `spatialleiden`).
  - Replaced deprecated `seed` with `rng`, dropped deprecated `numba_parallel` (`nhood_enrichment`) and `n_splits`/`n_jobs` (`co_occurrence`), and passed `table_key` consistently for `SpatialData` inputs.
  - Added `compat` (`0.13` default, `0.14` optional) for `write_h5ad` in `squidpy_graph.xml`.
- **Tabular export & sanitizers:**
  - Exported `spatial_autocorr` (`moranI`/`gearyC`) and `sepal` (`sepal_score`) results as tabular TSV (`tabular_output`) in `squidpy_graph.xml`.
  - Allowed biological label characters (`+`, `/`, `(`, `)`) in `sanitize_query`, allowed `,` and spaces in comma-separated list inputs, and skipped empty entries when splitting lists.

---

## Maintainer Notes & TODOs for Next Version

- **Conda vs. container:** Once `squidpy>=1.8.4` is available on `conda-forge`, prefer `<requirement type="package">` over a custom Docker `<container>` (and keep `anndata`, `python-igraph`, `leidenalg`, `spatialleiden`, `zip`, and `unzip` pinned in `macros.xml`).
- **Python & AnnData compatibility:**
  - `anndata>=0.14.0` requires **Python ≥ 3.13**; verify `spatialdata` and `zarr>=3` compatibility before bumping either package.
  - Keep `compat='0.13'` as the default for `write_h5ad` until downstream Galaxy tools (`scanpy`, `anndata`, `spatialdata`, `liana`) all support `0.14` indexed-key encoding. Note that `compat='0.14'` stores keys as indexed HDF5 groups (`obs/column_*`, `uns/key_*`), so `has_h5_keys` assertions for named keys only apply to `0.13`.
- **Upstream removals to watch:**
  - `squidpy>=1.9.0`: removes legacy `gr.spatial_neighbors` and `gr.calculate_niche` (already migrated here).
  - `squidpy>=1.10.0`: removes deprecated `seed`, `numba_parallel`, `backend`, and `co_occurrence` `n_splits`/`n_jobs` (already removed here; keep using `rng`).
- **Geary's C analytic p-values:** `squidpy>=1.8.2` fixed Geary's C normality variance, so `var_norm`/`pval_norm` differ from `<=1.8.1`.
