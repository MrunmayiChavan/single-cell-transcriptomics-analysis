# Single-Cell RNA-seq Analysis and Donor-Level Pseudobulk Framework

A modular Python pipeline (`Scanpy`, `AnnData`, `Scrublet`, optional `scvi-tools`, `PyDESeq2`, and `GSEApy`) for droplet single-cell transcriptomics quality control, capture-batch doublet detection, graph clustering, putative annotation, and donor-level pseudobulk differential expression.

---

## 1. Project Overview

`single-cell-transcriptomics-analysis` implements a five-stage Python CLI workflow (`scripts/01`–`05` orchestrated by `scripts/run_pipeline.py`) backed by typed modules in `src/scrna_pipeline/`. Configured against paired human peripheral blood mononuclear cell (PBMC) cohorts (`GSE96583`, unstimulated vs. $\text{IFN-}\beta$ stimulation across 8 donors), the architecture preserves raw integer UMI counts alongside log-normalized embeddings so cell-level exploratory clustering never contaminates donor-level statistical hypothesis testing.

---

## 2. Scientific Background and Motivation

Droplet scRNA-seq measures expression across tens of thousands of individual cells, creating severe statistical pitfalls when single cells are treated as independent observations during condition comparisons. Treating cells from the same donor as biological replicates—**pseudoreplication**—dramatically inflates false discovery rates because cells within a donor share genetic background and technical capture variation (Squair et al., 2021). Similarly, running doublet simulation across pooled capture runs distorts heterotypic doublet detection, and passing batch-integrated latent coordinates into count models distorts variance estimates.

Aggregating unnormalized integer counts per `(donor_id, condition, cell_type)` shifts inference back to biological donors as the proper statistical unit while retaining single-cell resolution for QC, clustering, and marker inspection.

---

## 3. Objectives and Key Capabilities

1. **Raw Count Preservation and Cell/Gene Filtering:** Store unmodified integer UMI counts immutably in `adata.layers["counts"]` and filter empty barcodes, low-gene outliers, high-complexity multiplets (`200 <= n_genes <= 3500`), and elevated mitochondrial RNA fractions (`pct_counts_mt <= 10.0%`).
2. **Per-Batch Doublet Scoring:** Execute `Scrublet` (`0.2.3`) independently within each physical capture library (`batch_column`) so simulated artificial doublets reflect co-encapsulated backgrounds.
3. **Normalisation, Dimensionality Reduction and Clustering:** Compute `normalize_total(1e4)` + `log1p`, select top 2,000 batch-aware `seurat_v3` highly variable genes, build PCA (`X_pca`) or optional `scVI` latent representations (`X_scVI`), and construct k-NN graphs, UMAPs, and Leiden clusters (`random_seed = 42`).
4. **Separated Putative Annotation:** Distinguish automated PBMC marker-panel scoring (`putative_automated_label`) and descriptive cluster markers from optional manual expert overrides (`curated_cell_type` via `annotation_source`).
5. **Donor Pseudobulk Differential Expression and Enrichment:** Aggregate raw UMI counts per `(donor_id, condition, cell_type)`, filter under-sampled donor replicates (`min_cells_per_pseudobulk = 20`, `>= 3` donors/condition), fit paired `PyDESeq2` (`~ donor_id + condition`), and execute Wald-statistic-ranked `GSEApy` enrichment.

---

## 4. Workflow Architecture

![Single-Cell Workflow Diagram](./examples/synthetic/single_cell_workflow_architecture.svg)

*Five-stage workflow separating cell-level quality control and clustering from donor-level pseudobulk negative binomial inference.*

---

## 5. Methodology and Technical Stack

| Analytical Layer | Software & Pinned Versions | Analytical Responsibility |
| --- | --- | --- |
| **Core Single-Cell Stack** | Python (`3.11.9`), `anndata` (`0.10.8`), `scanpy` (`1.10.2`), `leidenalg`, `python-igraph` | Integer count validation, QC, HVG selection, PCA, UMAP, Leiden clustering |
| **Doublets & Integration** | `scrublet` (`0.2.3`), optional `scvi-tools` (`1.1.6`) | Per-batch doublet scoring; optional batch-corrected k-NN latent space |
| **Pseudobulk DE & GSEA** | `pydeseq2` (`0.4.11`), `gseapy` (`1.1.3`) | Paired-donor negative binomial GLM and `prerank` gene-set enrichment |
| **Scientific Python & Tests** | `pandas`, `numpy`, `scipy`, `scikit-learn`, `matplotlib`, `seaborn`, `pytest`, `ruff` | Aggregation diagnostics, plotting wrappers, HTML/MD reports, unit tests |

---

## 6. Key Computational and Statistical Features

- **Anti-Pseudoreplication Guardrails:** `src/scrna_pipeline/pseudobulk.py` sums unnormalized counts by `(donor_id, condition)` within each cell population, logs excluded sparse donor pools (`< 20` cells), verifies design matrix rank prior to `PyDESeq2`, and avoids cell-level condition p-values.
- **Putative vs. Verified Cell Identity Boundary:** Cluster-vs-rest Wilcoxon markers (`cluster_markers_wilcoxon.tsv`) reflect post-selection clustering bias and are flagged strictly as exploratory annotation aids rather than FACS/CITE-seq verified identities.
- **Embedding Isolation:** Optional `X_scVI` or `X_pca` coordinates drive UMAP and Leiden neighbourhood graphs only and never enter differential expression models.

---

## 7. Visualisations and Example Outputs

The visualisations below demonstrate the planned figure layouts using synthetic tabular fixtures in [`examples/synthetic/`](./examples/synthetic/README.md) (`SYNTH_CAP_B1..B2`, `SYNTH_D01..D02`).

### Quality Control and Per-Batch Doublet Diagnostics
![QC Distribution Plots](./examples/synthetic/single_cell_qc_distributions.svg)
*Three-panel QC overview displaying (A) genes per barcode with filtering thresholds, (B) mitochondrial transcript percentages, and (C) per-batch `Scrublet` doublet proportions.*

### Clustering and Cell-Population Composition
| UMAP Embedding (Putative Clusters & Condition) | Capture-Library Composition |
| :---: | :---: |
| ![UMAP Embedding](./examples/synthetic/umap_cell_clusters.svg) | ![Population Composition](./examples/synthetic/cell_population_composition.svg) |
| *Non-metric UMAP neighborhood projection colored by putative label (A) and condition (B).* | *Filtered singlet proportions across donor capture libraries.* |

### Marker Expression and Donor-Level Pseudobulk Inference
| Canonical Panel Marker Dot Plot | Donor Pseudobulk Audit & PyDESeq2 Volcano |
| :---: | :---: |
| ![Marker Heatmap](./examples/synthetic/marker_gene_expression_dotplot.svg) | ![Pseudobulk Analysis](./examples/synthetic/pseudobulk_differential_expression_overview.svg) |
| *Fraction of expressing cells and mean scaled `log1p` expression across clusters.* | *Replicate cell-count eligibility check (A) and paired-donor volcano (B).* |

---

## 8. Repository Structure

```text
single-cell-transcriptomics-analysis/
├── .github/                  # Issue/PR templates and manual workflow_dispatch CI
├── configs/                  # analysis_config.yaml and marker_panel_pbmc.yaml
├── data/                     # GSE96583 download instructions (no committed .h5ad files)
├── docs/                     # methodology.md, interpretation_and_limitations.md, reproducibility.md
├── examples/
│   ├── sample_metadata_gse96583.csv
│   └── synthetic/            # Synthetic tables, metadata JSON, and SVG visualisations
├── figures/                  # Export specifications for pipeline plots
├── notebooks/                # Exploratory notebook walkthrough template
├── results/                  # Target directory for local pipeline runs
├── scripts/                  # 01_qc_and_doublets.py .. 05_generate_report.py & run_pipeline.py
├── src/scrna_pipeline/       # Typed modular Python package
├── tests/                    # Offline unit tests (test_config, test_pseudobulk, test_qc)
├── environment.yml
└── requirements.txt
```

---

## 9. Installation and Usage Instructions

Full setup notes appear in [`docs/reproducibility.md`](./docs/reproducibility.md):

```bash
# Create full environment (includes Scrublet and optional scvi-tools)
conda env create -f environment.yml
conda activate scrna-transcriptomics-analysis

# Run static linting and offline unit tests
ruff check src scripts tests
PYTHONPATH=src pytest -v tests

# Execute pipeline once data/raw/gse96583_pbmc.h5ad is available
PYTHONPATH=src python3 scripts/run_pipeline.py --config configs/analysis_config.yaml
```

---

## 10. Validation, Data Provenance and Scientific Limitations

- **Validation Status:** Core Python modules (`src/scrna_pipeline/`), CLI scripts, and unit tests (`tests/`) are authored and statically inspected; end-to-end pipeline execution on `GSE96583` and runtime test execution remain pending. See [`docs/reproducibility.md`](./docs/reproducibility.md) and portfolio [`VALIDATION.md`](../bioinformatics-portfolio/VALIDATION.md).
- **Data Provenance:** Reference configuration targets NCBI GEO `GSE96583` (`GSM2560248` / `GSM2560249`). All example figures and tables in `examples/synthetic/` are non-empirical synthetic representations.
- **Scientific Limitations:** Donor count (`n <= 8` per condition in `GSE96583`) governs statistical power, causing rare clusters (`< 20` cells/donor) to be skipped; UMAP distances are non-metric and do not measure global biological divergence; marker-based cluster names are putative computational hypotheses; and formal ambient RNA (`SoupX`/`CellBender`) or compositional abundance models (`scCODA`) remain unimplemented future extensions.

---

## 11. References and Licence

- Kang HM, Subramaniam M, Targ S, et al. (2018). *Multiplexed droplet single-cell RNA-sequencing using natural genetic variation.* *Nature Biotechnology* 36(1):89–94. `DOI: 10.1038/nbt.4042`, `PMID: 29227470`.
- Squair JW, Gautier M, Kathe C, et al. (2021). *Confronting false discoveries in single-cell differential expression.* *Nature Communications* 12:5692. `DOI: 10.1038/s41467-021-25960-2`, `PMID: 34584091`.
- Wolf FA et al. (2018), *Genome Biology* (`10.1186/s13059-017-1382-0`); Wolock SL et al. (2019), *Cell Systems* (`10.1016/j.cels.2018.11.005`); Gayoso A et al. (2022), *Nature Biotechnology* (`10.1038/s41587-021-01206-w`); Muzellec B et al. (2023), *Bioinformatics* (`10.1093/bioinformatics/btad547`).
- **Citation & Licence:** Author placeholders remain marked in [`CITATION.cff`](./CITATION.cff) for pre-release completion. Distributed under the **MIT License** ([`LICENSE`](./LICENSE)).
