---
name: rareq-analysis
description: Identify rare cell populations in scRNA-seq and cell-segmented spatial datasets using RareQ (Q-value-guided network propagation). Use when users want to discover rare cell types, handle multi-modal data (scRNA/scATAC/CITE-seq/Xenium), or perform consensus clustering for robust rare cell detection.
---

# RareQ Analysis Skill

RareQ is an R package for identifying rare cell populations in single-cell and cell-segmented spatial datasets using **Q-value-guided network propagation**. It is accurate, scalable, and robust.

## Capabilities

- **scRNA-seq rare cell identification** (Jurkat and PBMC examples)
- **Joint scRNA/scATAC-seq multiome analysis**
- **CITE-seq (RNA + ADT) analysis**
- **Cell-segmented Xenium spatial analysis**
- **Consensus clustering** via `ConsensusRare` for stability validation

---

## Workflow

### Step 1: Install RareQ

```r
# Requires R >= 4.0.0, Seurat >= 4.0.2, Signac >= 1.9.0 (for scATAC)
library(devtools)
install_github("fabotao/RareQ")
```

### Step 2: Standard scRNA-seq Preprocessing

Standard Seurat preprocessing before RareQ:

```r
library(Seurat)
library(RareQ)

# Create object from counts
sc_object <- CreateSeuratObject(counts = counts, project = "project", min.cells = 3)
sc_object <- NormalizeData(sc_object)
sc_object <- FindVariableFeatures(sc_object, nfeatures = 2000)
sc_object <- ScaleData(sc_object)
sc_object <- RunPCA(sc_object, npcs = 50)
sc_object <- RunUMAP(sc_object, dims = 1:50)
sc_object <- FindNeighbors(
  object = sc_object,
  k.param = 20,
  compute.SNN = FALSE,
  prune.SNN = 0,
  reduction = "pca",
  dims = 1:50,
  force.recalc = FALSE,
  return.neighbor = TRUE
)
```

### Step 3: Identify Rare Cell Populations

#### Basic — `FindRare` (fast, deterministic)

```r
# Find rare cell clusters
cluster <- FindRare(sc_object, k = 6, Q_cut = 0.6, ratio = 0.2)
table(cluster)

# Add to Seurat object
sc_object$cluster <- cluster
DimPlot(sc_object, group.by = "cluster")
```

#### Advanced — `ConsensusRare` (slower, stability validated)

```r
cluster <- ConsensusRare(
  sc_object,
  assay = "RNA",
  reduction = "pca",
  dims = 1:50,
  k.param = 20,
  k = 6,
  Q_cut = 0.6,
  ratio = 0.2,
  reps = 30
)
table(cluster)
```

---

## Key Parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `k` | Number of nearest neighbors for Q-value computation | 6 |
| `Q_cut` | Q-value threshold for cluster merging (0-1) | 0.6 |
| `ratio` | Threshold for merging clusters based on neighbor-link ratios | 0.2 |
| `max_iter` | Max propagation iterations before stopping | 100 |
| `reps` | Number of shuffled runs for ConsensusRare | 30 |

### Parameter Tuning Guide

- **Increase `k`** if you have large datasets (>50k cells)
- **Lower `Q_cut`** (e.g., 0.5) for stricter rare cell boundaries
- **Raise `ratio`** (e.g., 0.3) to reduce over-clustering
- **Use ConsensusRare** when you need confidence scores or have noisy data

---

## Key Files

- `R/FindRare.R` — Main rare cell identification function
- `R/ConsensusCluster.R` — Consensus clustering wrapper
- `R/functions.R` — Core Q-value propagation algorithms
- `Tutorials/scRNA_analysis.Rmd` — Full scRNA-seq tutorial
- `Tutorials/Consensus_Tutorial.Rmd` — ConsensusRare tutorial
- `Tutorials/Xenium_spatial_analysis.Rmd` — Xenium spatial analysis
- `Simulation/Simulated_PBMC1_2_3.py` — PBMC simulation

## Example Data

- Jurkat example: `data/Jurkat.RDS` (included in repo)
- Tutorial datasets: https://zenodo.org/records/17190972/files/Tutorial_example.rar
- Simulation datasets: https://zenodo.org/records/17190972/files/simulation.rar

---

## Execution Pattern

**For scRNA-seq data:**
```bash
# In R console or script
library(RareQ)
source("R/FindRare.R")  # if installing from local repo
cluster <- FindRare(seu_object)
```

**From local repo (without devtools):**
```r
# Add local repo to library path
.libPaths("/path/to/RareQ")
library(RareQ)
```
