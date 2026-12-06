---
name: scrna-core
description: The core single-cell RNA-seq workflow from a count matrix to clusters and markers, written for ports to several toolkits.
version: 0.3.1
authors:
  - name: Levi Waldron
date: 2026-12-06
status: draft
type: atomic
# First definition: the citation is this repository's own DOI, the Zenodo concept DOI for all releases.
protocol_citation: "10.5281/zenodo.24892413"
collection_doi: "10.5281/zenodo.24892413"
key_packages: [scrapper, scran, scuttle, scater, bluster, Seurat, scanpy]
category: single-cell
tags: [scrna-seq, clustering, marker-genes, cross-toolkit]
---

# Core scRNA-seq workflow, for ports

Takes one count matrix through quality control, normalization, feature selection, PCA, a neighbour
graph, clustering and marker detection, and writes the result files listed under Step 8. It was
written for comparing toolkits on data with a known answer, so every step fixes an intent, not an
algorithm: each toolkit runs its own usual step at its own current defaults, and each step below
says so in a `**Fixes:**` line. A port is one implementation of the protocol in one toolkit.

## Materials

- **Input data:**
  - `/inputs/counts.h5`: a 10x HDF5 file (version 3) of counts with feature ids and barcodes. Counts
    must be non-negative. They should be integers; if they are not, warn and go on.
  - There is no annotation of genes or cells. The executor is not told what the dataset is.
- **Parameters**, all read from `/inputs/params.yaml`:
  - `seed`: the random seed, an integer. Every step of the toolkit that takes a seed must be given it.
  - `threads`: the number of threads the toolkit may use, default `4`.
  - `resolution_grid`: the resolutions at which the graph is clustered again in step 6; must be used
    as given.
  - `n_clusters_grid`: used in place of `resolution_grid` by a clustering method that takes the number
    of clusters and has no resolution.
  - `markers_top_n`: the number of rows per group written to `markers.csv`, default `200`.
  - The number of cell types or classes is not a parameter and must not be set from anywhere.
- **Software & Repositories:**
  - One toolkit per port: scrapper 1.8.0; scran 1.42.0, scuttle 1.24.0, scater 1.42.0 and
    bluster 1.24.0 (Bioconductor 3.24); Seurat 6.0.1 with presto 1.1.0 (commit `b5df6ee` of
    https://github.com/immunogenomics/presto); scanpy 1.13.0. "At its defaults" in a step means the
    defaults of these versions.
  - The classic Bioconductor port follows the OSCA book as published: OSCA.basic 1.20.0,
    Bioconductor 3.23, commit `71cb54c7f1d513bc199771af86ed1b94f359e276` of
    https://github.com/OSCA-source/OSCA.basic. This is the last release of the book; from
    Bioconductor 3.24 its pages redirect to another book.

## Steps

A port is one script per toolkit, run unchanged on every dataset. It must not hold gene names,
dataset names or constants chosen for a dataset, must not read anything but `/inputs`, and must
not compute a measure of agreement with any reference.

Every step carries a `**Fixes:**` line and a `**Reference implementation:**` line, in the form
proposed in waldronlab/agent-protocol-standard issue 79. The `**Fixes:**` line says what any
implementation must achieve. The reference implementations are four ports, each a
toolkit's own function at the default of the version given in Materials; their parameters bind only
the port that uses that toolkit. No one of the four is the reference for the others. Sentences
after the two lines hold for every implementation.

### Step 1: Quality control of cells

**Fixes:** intent. Any rule may be used that decides, for each cell, whether it is kept, and that
needs no annotation of genes. Keeping every cell is allowed.

**Reference implementation:**
- classic Bioconductor: `scuttle::perCellQCMetrics()` and `perCellQCFilters()`, on library size and
  genes detected.
- scrapper: the quality control inside `analyze.se()`, on the same two measures.
- Seurat and scanpy: no equivalent step. Neither removes a cell at its defaults.

Record for every input cell whether it was kept.

### Step 2: Normalization

**Fixes:** intent. Any method may be used that gives each kept cell one positive size factor and
log-transforms the counts divided by it.

**Reference implementation:**
- classic Bioconductor: `scran::quickCluster()`, `scran::computeSumFactors(min.mean = 0.1)` and
  `scuttle::logNormCounts()`.
- scrapper: the normalization inside `analyze.se()` (`normalizeRnaCounts.se()`), from library sizes.
- Seurat: `NormalizeData()`.
- scanpy: `sc.pp.normalize_total()` and `sc.pp.log1p()`.

### Step 3: Feature selection

**Fixes:** intent. Any method may be used that ranks genes by their variation across cells after
allowing for its dependence on the mean, and selects from the top. How many genes are selected is
the implementation's own choice.

**Reference implementation:**
- classic Bioconductor: `scran::modelGeneVar()` and `scran::getTopHVGs(prop = 0.1)`.
- scrapper: the selection inside `analyze.se()` (`chooseRnaHvgs.se()`).
- Seurat: `FindVariableFeatures()`.
- scanpy: `sc.pp.highly_variable_genes()`.

### Step 4: Principal components analysis

**Fixes:** intent. Any method may be used that projects the kept cells on leading principal
components of the selected genes' log-values. How many components are computed, how many are passed
on, and whether genes are scaled first are the implementation's own choices.

**Reference implementation:**
- classic Bioconductor: `scran::fixedPCA(subset.row = <selected genes>)`.
- scrapper: the PCA inside `analyze.se()` (`runPca.se()`).
- Seurat: `ScaleData()` and `RunPCA()`; the components passed on are the `dims` of `FindNeighbors()`.
- scanpy: `sc.pp.pca()`.

Seed the method with `seed`. Report the components that are passed on to step 5, and their loadings.

### Step 5: Neighbour graph

**Fixes:** intent. Any method may be used that builds a graph on the kept cells from each cell's
nearest neighbours in the components of step 4. The number of neighbours and the weights are the
implementation's own choices.

**Reference implementation:**
- classic Bioconductor: the graph inside `scran::clusterCells(use.dimred = "PCA")`, built by
  `bluster::NNGraphParam()`.
- scrapper: the graph inside `analyze.se()` (`buildSnnGraph()`).
- Seurat: `FindNeighbors()`.
- scanpy: `sc.pp.neighbors()`.

### Step 6: Clustering

**Fixes:** intent. Any community detection may be used that assigns every cell of the graph of
step 5 to one cluster.

**Reference implementation:**
- classic Bioconductor: `scran::clusterCells()` with `bluster::NNGraphParam()`, whose method is
  walktrap. It has no resolution; `igraph::cut_at()` on its hierarchy takes the number of clusters.
- scrapper: `clusterGraph()`, with `multilevel.resolution` as the resolution.
- Seurat: `FindClusters()`, with `resolution`.
- scanpy: `sc.tl.leiden()`, with `resolution`.

Cluster the graph once at the method's defaults. Then cluster the same graph at every value of
`resolution_grid` (or of `n_clusters_grid`, for a method without a resolution), changing nothing
else. Keep the graph, so that the graph can be clustered again later at further values, changing
nothing else.

### Step 7: Marker detection

**Fixes:** intent. Any method may be used that scores every gene for every cluster of the default
clustering of step 6 against the other clusters, and orders the genes of each cluster by that
score.

**Reference implementation:**
- classic Bioconductor: `scran::scoreMarkers()`, ordered by `mean.AUC`.
- scrapper: the marker scoring inside `analyze.se()` (`scoreMarkers.se()`), in the order it returns.
- Seurat: `FindAllMarkers()`, in the order it returns. With the optional presto package installed
  Seurat uses it for the same test, and the order of genes that tie changes.
- scanpy: `sc.tl.rank_genes_groups()`, in the order it returns.

Report the top `markers_top_n` genes per cluster in that order.

### Step 8: Write the result files

**Fixes:** algorithm. The files and columns below are fixed for every implementation, so that the
results of different toolkits can be compared.

Write to `/out/`. Tables are CSV with a header; cells are identified by barcode and features by the
id in `counts.h5`. A file is omitted when the toolkit does not produce it. Compute no measure of
agreement with any reference.

| File | Columns | Note |
|---|---|---|
| `result.yaml` | `outcome` (`completed`, `refused` or `failed`), `observation`, `warnings`, then `n_cells_in`, `n_cells_kept`, `n_features_kept`, `n_hvg`, `n_clusters`, `grid_parameter` (`resolution` or `n_clusters`), `n_pcs_computed`, `n_pcs_used` | |
| `cells.csv` | `cell`, `qc_pass`, `size_factor`, `cluster` | One row per input cell, including cells that failed step 1. `cluster` is the clustering at the defaults. |
| `clusters_grid.csv` | `cell`, then one column per grid value, named by the value | Kept cells only |
| `features.csv` | `feature`, `mean`, `variance`, `hvg`, `hvg_rank` | Mean and variance of the normalized values, on the scale used for feature selection |
| `pca.csv` | `cell`, `PC1`... | The components passed to step 5; kept cells only |
| `pca_loadings.csv` | `feature`, `PC1`... | The selected genes |
| `neighbors.csv` | `cell`, `rank`, `neighbor` | The neighbours behind the graph that was clustered |
| `markers.csv` | `group`, `feature`, `rank`, `effect`, `effect_name`, `p_value` | `p_value` empty where the toolkit has none |
| `run.yaml` | toolkit, package versions, BLAS and LAPACK paths, threads, seed, seconds per step, departures from the protocol | |

## Notes

- How each port carries out a step, and any departure, is recorded in the `departures` field of
  `run.yaml`. Known ones:
  - Seurat and scanpy have no default cell filter, so step 1 keeps every cell there. The thresholds
    in their tutorials were chosen by eye for one dataset.
  - The classic port's quality control has no mitochondrial or spike-in term, since the inputs carry
    no annotation.
  - The classic port's default clustering (walktrap) has no resolution; its grid is a cut of the
    walktrap hierarchy at each value of `n_clusters_grid`.
  - scrapper has no reader for 10x files; the matrix is read for it with `HDF5Array::TENxMatrix()`.
  - scrapper's `analyze.se()` does not return its graph; the port rebuilds it with the same call
    and records a departure if the rebuilt graph does not reproduce the default clustering.
- Runs take seconds to minutes with 4 cores and under 16 GB. Marker detection in Seurat without the
  optional presto package took minutes on a few hundred cells.

## History & Reviews

### Version 0.3.1 (2026-12-06)

#### Changes
- Cites this repository's Zenodo DOI, 10.5281/zenodo.24892413, as a first definition.

#### Reviews
*No reviews yet.*

### Version 0.3.0 (2026-12-06)

#### Changes
- Published in `lwaldron/sc-agent-protocols`. The result files are listed in the protocol itself
  (Step 8) and the references to the test suite it was written for are removed. No step asks for
  anything new.

#### Reviews
*No reviews yet.*

### Version 0.2.0 (2026-12-05)

#### Changes
- Every step has a `**Fixes:**` line and a `**Reference implementation:**` line, as proposed in
  waldronlab/agent-protocol-standard issue 79. No step asks for anything new, and the ports are
  unchanged.
- Seurat's library holds presto.

#### Reviews
*No reviews yet.*

### Version 0.1.0 (2026-12-05)

#### Changes
- First draft, written with the four ports for the first full run of the anchors.

#### Reviews
*No reviews yet.*
