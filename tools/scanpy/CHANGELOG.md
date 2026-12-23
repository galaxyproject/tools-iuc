# Scanpy Galaxy Suite Changelog

## 1.13.0+galaxy1
- `scanpy_inspect`: Added `transformer` to `pp.neighbors`, and `rankby_abs` and `mask_var` to `tl.rank_genes_groups`.
- `scanpy_cluster_reduce_dimension`: Added `key_added` (`out=A.obsm[...]`) to `pp.pca`, `tl.tsne`, and `tl.umap`.
- `scanpy_plot`: Added `groupby` to `pl.rank_genes_groups_*` (`heatmap`, `dotplot`, `stacked_violin`, `matrixplot`, `tracksplot`), `key` to `pl.rank_genes_groups` and `pl.rank_genes_groups_violin`, and `ylabel` and `order` to `pl.violin`.

## 1.13.0+galaxy0
- **Core versions:** Updated `scanpy` to `1.13.0`, `anndata` to `0.14.0`, `scikit-learn` to `1.10.0` (`scanpy_inspect`), and added `illico` `0.7.1`.
- **AnnData 0.14 write compatibility:** Added `compat` (`0.13` default, `0.14` optional) in `macros.xml` for all `write_h5ad` outputs; kept `@VITESSCE_ACTIVATE@` pinned to `compat='0.13'`.
- **New methods & parameters:**
  - `scanpy_normalize`: Added `pp.normalize_shifted_clr`, `experimental.pp.normalize_pearson_residuals`, and `normalize_by_obs`.
  - `scanpy_remove_confounders`: Migrated from `external.pp.bbknn` / `harmonypy` to Scanpy's built-in `pp.bbknn` and `pp.harmony_integrate` (`harmony2`/`harmony1`); dropped `bbknn` and `harmonypy` requirements.
  - `scanpy_inspect`: Added `method='wilcoxon_illico'` and `mean_in_log_space` to `tl.rank_genes_groups`; added `freeman_tukey`; updated `logreg` parameters for `scikit-learn 1.10.0` (`l1_ratio` / `alpha`, dropped `multi_class` / `penalty`).
  - `scanpy_filter`: Added `layer` (`use=`) to `tl.filter_rank_genes_groups`.
  - `scanpy_cluster_reduce_dimension`: Added `compatibility_layout` to `tl.umap`.
  - `scanpy_plot`: Added `pl.embedding` and `ncols` to `pl.violin` / `pl.paga` / `pl.paga_compare`.
- **Scanpy 1.13 API migration:** Switched `sc.read_h5ad` → `sc.io.read_h5ad`, `random_state` → `rng`, and `layer`/`obsm`/`use_rep`/`key_added`/`neighbors_key`/`mask_*`/`batch_key`/`keys`/`inplace`/`copy=False` to `anndata.acc.A` (`use=`/`out=`/`mask=`/`batch=`/`covariates=`).

## TODO & Notes for Next Version (Scanpy 2.0+)
- **`wilcoxon_illico` removal:** Scanpy 2.0 removes the `wilcoxon_illico` flavor and makes `illico` the default `wilcoxon` backend — drop the separate `wilcoxon_illico` option when upgrading to 2.0.
- **Deprecated functions to remove:** `pp.recipe_weinreb17` (`scanpy_normalize`) and `external.pp.scanorama_integrate` (`scanpy_remove_confounders`) are deprecated in 1.13 and slated for removal.
- **`scikit-learn` `liblinear` removal:** Deprecated in `scikit-learn 1.10` and removed in `1.12` (binary-only since `1.8`). Replace with `newton-cd` / `newton-cd-gram` (or remove) on the next `scikit-learn` bump.
- **AnnData `compat` & Vitessce:** Revisit switching default `compat` from `0.13` to `0.14` once downstream tools support indexed HDF5 keys. Keep `compat='0.13'` + `allow_write_nullable_strings = False` in `@VITESSCE_ACTIVATE@` until `vitessce/easy_vitessce#75` is resolved.
- **`tl.dpt` custom neighbors:** Still uses `neighbors_key` when non-empty because `use=` expects a `MultiAcc` including `X_diffmap`; revisit when `neighbors_key` is removed in Scanpy 2.0.
- **`illico` bioconda build:** `illico 0.7.1` build `0` only has `py315` builds (due to `python >=3.11,<4.0` in `host:`); keep in mind if pinning other packages that lack `py315` builds, or rebuild `illico` with unpinned `python` + `skip: true # [py < 311]`.
- **Optional future addition:** `tl.leiden(..., flavor="networkit")` was skipped to avoid adding the heavy `networkit` dependency.
