# AnnData Galaxy Suite Changelog

## 0.14.0+galaxy1
- **`anndata_manipulate`:** Text parameters of `flag_genes`, `rename_categories`, `rename_obs`, `rename_var`, `split_on_obs`, `copy_obs`, `copy_uns`, `copy_embed`, `copy_layers`, `copy_X`, `map_categories`, `swap_layer_X`, `obs_to_obsm`, `set_var_names` and `obs_to_onehot_adata` are written into the generated script as `json.dumps` string literals assigned to variables, instead of being interpolated into Python code.

## 0.14.0+galaxy0
- **Core versions:** Updated `anndata` to `0.14.0` and `scanpy` to `1.13.0` in `macros.xml` (requires Python `>=3.13`).
- **AnnData 0.14 write compatibility:** Added `param_write_compat` (`compat`: `'0.13'` default for backward compatibility, `'0.14'` optional for indexed HDF5 keys allowing `/` or `:` in names and accessor encoding) in `macros.xml`, wired into `anndata_import.xml` and `anndata_manipulate.xml` (including `split_on_obs`).
- **`anndata_import`:**
  - Removed `loom` import (`ad.io.read_loom` was removed in AnnData `0.14.0`).
  - Migrated `sc.read_10x_h5` / `sc.read_10x_mtx` → `sc.io.read_10x_h5` / `sc.io.read_10x_mtx`.
  - Added tabular import support for spatial coordinate columns (`obsm['spatial']`), observation metadata columns (`obs`), and custom `obs_index` column (ported from PR #9162 with validation fixes).
- **`anndata_manipulate`:**
  - Added `map_categories`, `swap_layer_X`, `obs_to_obsm`, `set_var_names`, and `obs_to_onehot_adata`.
  - Fixed `rename_categories` to safely check structured arrays in `adata.uns` (compatible with pandas 3 / AnnData 0.14).

## TODO & Notes for Next Version
- **`modify_loom.xml`:** `adata.write_loom` was removed in AnnData `0.14.0`, and `modify_loom.xml` shares `@TOOL_VERSION@` from `macros.xml`. Either pin `modify_loom.xml` to `anndata <0.14`, rewrite the `h5ad → loom` export using `loompy` directly, or retire `modify_loom.xml` from the suite.
- **`ad.io.read_h5ad` migration:** `anndata_export.xml` and `anndata_inspect.xml` still call `ad.read_h5ad(...)`; switch to `ad.io.read_h5ad(...)` on the next update.
- **AnnData `compat` default:** Keep default `compat='0.13'` until downstream Galaxy single-cell/spatial tools (`scanpy`, `squidpy`, `spatialdata`, `easy_vitessce`) support reading AnnData `0.14` indexed-key HDF5 layouts; note `has_h5_keys` tests for `compat='0.14'` must assert indexed keys (`obs/columns`, `var/columns`, `uns/keys`, etc.).
- **Deprecated `anndata` readers (`0.14+`):** Watch for future removal of legacy flat-file readers (`read_csv`, `read_text`, `read_excel`, `read_mtx`, `read_umi_tools`) or `write_csvs` in upcoming AnnData releases.
- **Profile version:** `macros.xml` is currently on Galaxy profile `25.0`; bump to `25.1` on the next refresh.
