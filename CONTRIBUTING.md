# Contributing Guidelines

Contributions to `single-cell-transcriptomics-analysis` are welcome, including bug fixes, QC/pseudobulk enhancements, marker-panel refinements, unit tests, and documentation updates.

## Engineering & Statistical Standards

1. **Python (`src/` and `scripts/`):**
   - Adhere to PEP 8 formatting (`ruff` compatible, max line length 100).
   - Include type annotations, docstrings, `logging` calls, and explicit input validation.
   - Add offline unit tests under `tests/` using tiny synthetic fixtures only.
2. **Statistical Rigour:**
   - Never treat individual cells as independent biological replicates for condition-level differential expression; aggregate raw integer counts per biological sample/donor.
   - Preserve raw unnormalized counts in `adata.layers["counts"]` for pseudobulk `PyDESeq2` modelling.
   - Document any threshold or model changes in `configs/analysis_config.yaml` and `docs/methodology.md`.
3. **Data Policy:**
   - Never commit `.h5ad`, `.h5`, `.mtx`, raw sequencing files, or unaggregated patient-level records.
