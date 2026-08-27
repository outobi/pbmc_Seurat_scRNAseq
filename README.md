# Annotated PBMC3K Analysis, Label Transfer, and Cell–Cell Communication with Seurat V5

This repository reproduces and annotates the [official Seurat PBMC3K guided clustering tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial), with additional explanations, visualizations, and extensions for learning and reproducibility.

The core analysis follows the established Seurat tutorial workflow rather than presenting an independently developed or novel pipeline. The repository’s added contributions are detailed educational commentary, explicit input/output descriptions, expanded visualizations, reproducible organization, a reference-based label-transfer extension, and an exploratory cell–cell communication extension.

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

### 03 — Exploratory cell–cell communication extension

File: `03_cell-cell_interaction_workflow.Rmd`

This document uses CellChat to infer potential ligand–receptor communication among broad reference-transferred PBMC populations. It includes:

- Transparent cell-group definition and minimum-size filtering
- Curated human ligand–receptor database selection
- Overexpressed signaling-gene and interaction identification
- Sender–receiver communication-probability inference
- Interaction-count and aggregate-strength networks
- Pathway-level summaries and ligand–receptor bubble plots
- Sender and receiver activity summaries
- Expression-based plausibility checks for a reproducibly selected pathway
- Reusable CellChat object and lightweight result tables

These results describe expression-supported communication potential. They do not demonstrate physical cell contact, protein activity, causal signaling, or differential communication between biological conditions.

## Repository structure

```text
pbmc_Seurat_scRNAseq/
├── 01_core_seurat_workflow.Rmd
├── 02_label_transfer_workflow.Rmd
├── 03_cell-cell_interaction_workflow.Rmd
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
- CellChat 2.2.0.9001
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
library(CellChat)
```

CellChat can be installed from its maintained GitHub repository:

```r
remotes::install_github("jinworks/CellChat")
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
5. Confirm that `objects/pbmc3k_label_transfer_complete.rds` was generated.
6. Open and knit `03_cell-cell_interaction_workflow.Rmd`.
7. Review the generated HTML reports and local outputs.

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

## Cell–cell communication results

Workflow 03 analyzed 2,634 cells across eight broad PBMC populations after excluding one four-cell group that did not meet the prespecified minimum of 10 cells. CellChat inferred:

- Significant sender–receiver ligand–receptor rows: 364
- Signaling pathways: 15
- Highest-ranked pathways by summed communication probability: MHC-I, CD99, MHC-II, MIF, and GALECTIN

The network is strongly influenced by MHC-I interactions involving CD8 receptors. These results are method-specific hypotheses from one non-spatial sample and are not evidence that the inferred signaling events occurred in vivo.

## Generated outputs

Workflow 02 creates:

```text
objects/pbmc3k_label_transfer_complete.rds
results/pbmc3k_cell_annotations.csv
results/pbmc3k_label_transfer_summaries.rds
results/*.csv
```

Workflow 03 creates:

```text
objects/pbmc3k_cellchat.rds
results/pbmc3k_cellchat_interactions.csv
results/pbmc3k_cellchat_pathways.csv
results/pbmc3k_cellchat_sender_receiver.csv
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
- CellChat edges are expression-supported hypotheses rather than measurements of physical communication.
- PBMC3K has no spatial information, condition contrast, or biological replicates for communication analysis.
- Small DC and Platelet populations should be interpreted more cautiously than abundant lymphoid and myeloid populations.

## Acknowledgments

The core workflow is based on the [official Seurat PBMC3K guided clustering tutorial](https://satijalab.org/seurat/articles/pbmc3k_tutorial). This repository reproduces and annotates that tutorial and does not claim independent development of its core pipeline.

The label-transfer extension uses Seurat and the Azimuth Human PBMC reference. The communication extension uses CellChat and its curated human ligand–receptor database.

## References

1. Hao Y, Stuart T, Kowalski MH, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. *Nature Biotechnology* (2023). https://doi.org/10.1038/s41587-023-01767-y

2. Hao Y, Hao S, Andersen-Nissen E, et al. Integrated analysis of multimodal single-cell data. *Cell* 184, 3573–3587.e29 (2021). https://doi.org/10.1016/j.cell.2021.04.048

3. Stuart T, Butler A, Hoffman P, et al. Comprehensive Integration of Single-Cell Data. *Cell* 177, 1888–1902.e21 (2019). https://doi.org/10.1016/j.cell.2019.05.031

4. 10X Genomics PBMC dataset and the official Seurat PBMC3K tutorial.

5. Jin S, Guerrero-Juarez CF, Zhang L, et al. Inference and analysis of cell–cell communication using CellChat. *Nature Communications* 12, 1088 (2021). https://doi.org/10.1038/s41467-021-21246-9
