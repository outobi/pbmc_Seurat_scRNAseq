# Annotated PBMC3K Analysis and Label Transfer with Seurat V5

This repository reproduces and annotates the [official Seurat PBMC3K guided clustering tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial), with additional explanations, visualizations, and extensions for learning and reproducibility.

The core analysis follows the established Seurat tutorial workflow rather than presenting an independently developed or novel pipeline. The repository’s added contributions are detailed educational commentary, explicit input/output descriptions, expanded visualizations, reproducible organization, and a separate reference-based label-transfer extension.

## Workflow organization

### 01 — Core Seurat PBMC3K workflow

File: `01_core_seurat_workflow.Rmd`

This document is an annotated reproduction of the official PBMC3K tutorial. It includes:

- 10X count-matrix loading
- Quality control and filtering
- Log normalization
- Highly variable feature selection
- Scaling
- Principal component analysis
- Graph-based clustering
- UMAP visualization
- Differential expression analysis
- Manual cluster annotation using canonical marker genes

Manual labels are saved in `manual_celltype`. They are cluster-level marker-based annotations and are not treated as independent ground truth.

### 02 — Reference-based label-transfer extension

File: `02_label_transfer_workflow.Rmd`

This document extends the core tutorial workflow using the external Azimuth Human PBMC reference. It includes:

- Versioned reference download and checksum validation
- Reference–query compatibility checks
- Reference–query anchor identification
- Transfer of three annotation levels
- Prediction-confidence analysis
- Manual and transferred ontology harmonization
- Confusion-matrix and concordance analysis
- Cluster- and confidence-stratified benchmarking
- Investigation of discordant cells and marker expression
- Reusable Seurat object, metadata, and summary-table outputs

The query’s original PBMC3K analysis remains LogNormalized. `FindTransferAnchors()` uses `normalization.method = "SCT"` because the external Azimuth reference was constructed using SCT normalization; this does not replace the query’s original core workflow.

## Repository structure

```text
pbmc_Seurat_scRNAseq/
├── 01_core_seurat_workflow.Rmd
├── 02_label_transfer_workflow.Rmd
├── analysis R script.R
├── README.md
├── .gitignore
└── hg19/
    ├── barcodes.tsv
    ├── genes.tsv
    └── matrix.mtx
```

The workflows also generate local directories that are intentionally excluded from Git:

```text
objects/       # Seurat objects and cached anchors
references/    # Downloaded Azimuth reference files
results/       # Per-cell annotations and summary tables
```

Knitted HTML reports are also excluded because they are generated from the tracked R Markdown files.

## Requirements

The completed workflow was tested with:

- R 4.4.3
- Seurat 5.4.0
- SeuratObject 5.3.0
- Azimuth 0.5.1
- dplyr 1.1.4
- ggplot2 4.0.1
- patchwork 1.3.2
- sctransform 0.4.2

Required R packages include:

```r
library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(Azimuth)
```

## Running the analysis

Clone the repository:

```bash
git clone https://github.com/outobi/pbmc_Seurat_scRNAseq.git
cd pbmc_Seurat_scRNAseq
```

Run the workflows in order:

1. Open and knit `01_core_seurat_workflow.Rmd`.
2. Confirm that `objects/pbmc3k_core.rds` was generated.
3. Open and knit `02_label_transfer_workflow.Rmd`.
4. The second workflow downloads and validates the external Azimuth PBMC reference when required.
5. Review the generated HTML report and local outputs.

The PBMC3K 10X files required by workflow 01 are stored in `hg19/`.

## Core workflow results

After quality control:

- Input cells: 2,700
- Retained cells: 2,638
- Retained genes: 13,714
- Unsupervised clusters: 9

The manual marker-based cluster labels are:

- Naive CD4 T
- Memory CD4 T
- CD8 T
- B
- CD14+ Mono
- FCGR3A+ Mono
- NK
- DC
- Platelet

## Label-transfer results

The external reference contains 36,433 cells. Reference mapping used:

- Shared mapping features: 3,573
- Reference dimensions: 50
- Transfer anchors: 2,946

Transferred annotation results:

| Reference level | Predicted cell types | Median prediction score |
|---|---:|---:|
| Level 1 — broad | 8 | 0.981 |
| Level 2 — intermediate | 24 | 0.883 |
| Level 3 — detailed | 40 | 0.695 |

After transparent ontology harmonization:

- All-cell annotation concordance: 89.2%
- Shared-ontology concordance: 92.2%
- Macro-class concordance: 92.3%
- Cohen’s kappa: 0.854

These values describe agreement between manual cluster annotation and reference-based cell-level annotation. They are not accuracy estimates against independently validated ground truth.

Most disagreements involved T-cell annotation:

- Manual CD4 T → transferred CD8 T: 166 cells
- Manual CD8 T → transferred Other T: 77 cells, primarily predicted as MAIT

Prediction confidence was lower among discordant cells, but disagreement was not automatically interpreted as error. Possible explanations include within-cluster heterogeneity, closely related immune-cell states, annotation-resolution differences, limited transcript detection, and reference–query differences.

## Generated outputs

Workflow 02 creates:

```text
objects/pbmc3k_label_transfer_complete.rds
results/pbmc3k_cell_annotations.csv
results/pbmc3k_label_transfer_summaries.rds
results/*.csv
```

The final Seurat object contains:

- Original Seurat clusters
- Manual marker-based labels
- Transferred labels at levels 1, 2, and 3
- Prediction scores
- Harmonized comparison labels
- Concordance classifications
- Confidence bands

Generated objects, downloaded references, result tables, and HTML reports are excluded from Git because they are reproducible and may be large.

## Data and reference sources

### PBMC3K query

The query dataset is the 10X Genomics PBMC3K dataset used by the official Seurat guided clustering tutorial.

### External PBMC reference

Workflow 02 uses the versioned Azimuth Human PBMC reference associated with Hao et al. (2021):

- [Zenodo record 4546839](https://zenodo.org/records/4546839)
- Reference version reported by Azimuth: 1.0.0
- Reference files are downloaded locally and validated using recorded MD5 checksums.

## Interpretation notes

- Manual labels are predetermined cluster-level annotations based on canonical markers.
- Transferred labels are cell-level predictions supported by an external reference.
- Prediction scores measure reference-mapping support and do not prove biological correctness.
- The 0.75 confidence threshold used in the workflow is a descriptive screening threshold, not a validated exclusion criterion.
- Canonical-marker plots for discordant cells are qualitative diagnostics, not independent validation.
- Fine-resolution level-3 predictions should be interpreted more cautiously than broad level-1 predictions.

## Acknowledgments

The core workflow is based on the [official Seurat PBMC3K guided clustering tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial). This repository reproduces and annotates that tutorial and does not claim independent development of its core pipeline.

The label-transfer extension uses Seurat and the Azimuth Human PBMC reference.

## References

1. Hao Y, Stuart T, Kowalski MH, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* (2023). https://doi.org/10.1038/s41587-023-01767-y

2. Hao Y, Hao S, Andersen-Nissen E, et al. Integrated analysis of multimodal single-cell data. *Cell* 184, 3573–3587.e29 (2021). https://doi.org/10.1016/j.cell.2021.04.048

3. Stuart T, Butler A, Hoffman P, et al. Comprehensive Integration of Single-Cell Data. *Cell* 177, 1888–1902.e21 (2019). https://doi.org/10.1016/j.cell.2019.05.031

4. 10X Genomics PBMC dataset and the official Seurat PBMC3K tutorial.