# scvi-tools Galaxy Suite Changelog

## 1.5.3+galaxy0
- **Initial release:** Added `scvi-tools` (`1.5.3`) tool suite with `anndata` `0.14.0` and `scanpy` `1.13.0` (CPU-only execution via `accelerator="cpu"`, respecting `GALAXY_SLOTS`).
- **`scvi_integrate`:**
  - `SCVI` unsupervised batch integration, optional `get_normalized_expression`, optional `differential_expression` TSV, and optional training-loss TSV/plot (`png`/`pdf`/`svg`).
  - `SCANVI` semi-supervised integration and cell-type label transfer (with optional `SCVI` pretraining in the same job and external query projection via `SCANVI.load_query_data`).
- **`scvi_spatial`:**
  - `DestVI` multi-resolution spatial deconvolution (`CondSCVI` reference training + `DestVI.from_rna_model` spatial fitting in one job).
  - `RESOLVI` (`scvi.external.RESOLVI`) spatial background and neighbor diffusion spillover denoising (unsupervised and semi-supervised modes).
- **AnnData `0.14.0` compatibility:** Exposed `compat` (`0.13` default, `0.14` optional) across all `write_h5ad` outputs.

## TODO & Notes for Future Releases
- **Additional multimodal & epigenomics models:** Add wrappers for `TOTALVI` (CITE-seq RNA + protein), `MULTIVI` (paired/unpaired multiome), `PEAKVI` (scATAC-seq), and `SCVIVA` (spatial niche representation). *(Skipped `Tangram` and `SOLO` as they are already covered in `tools-iuc` by `tissue`, `scanpy` `pp.scrublet`, and `scdblfinder`.)*
- **`scviva-tools` migration (`scvi-tools >= 1.6`):** `DestVI` and `RESOLVI` emit a `FutureWarning` in `1.5.3` noting their upcoming move to the `scviva-tools` companion package in `scvi-tools` `1.6`; add `scviva-tools` requirement and update imports when bumping to `1.6+`.
- **Safe cross-job model persistence (`safetensors` + JSON):** Upstream `model.save()` / `model.load()` relies on `torch.load(..., weights_only=False)` (Python `pickle`); investigate exporting `module.state_dict()` as `safetensors` paired with a plain JSON metadata file (`init_params_`, `var_names`, `setup_args`) so pretrained `SCVI`, `SCANVI` (scArches reference), and `CondSCVI` weights can be reused across separate Galaxy jobs without retraining.
- **GPU execution:** Force `accelerator="cpu"` for initial CPU-compatible deployment; expose optional GPU acceleration (`accelerator="auto"`) once GPU destinations are configured.

<!-- TODO: Future expansion: add TOTALVI (CITE-seq h5mu/h5ad), MULTIVI (paired/unpaired multiome), PEAKVI (scATAC-seq), SCVIVA / scviva-tools (DestVI & RESOLVI move to scviva-tools in scvi-tools >= 1.6), pickle-free cross-job model persistence via safetensors (state_dict) + JSON metadata (init_params_, var_names, setup_args) to reuse pretrained SCVI/SCANVI/CondSCVI weights without retraining, and optional GPU acceleration (accelerator="auto"). -->