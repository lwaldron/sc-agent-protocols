---
name: scrna-core
description: The core single-cell RNA-seq workflow from a count matrix to clusters and markers, written for ports to several toolkits.
version: 0.4.1
authors:
  - name: Levi Waldron
date: 2026-12-24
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

- **Input data**, given by whoever runs the protocol, who also names the directory for the results:
  - `counts`: a 10x HDF5 file (version 3) of counts with feature ids and barcodes. Counts must be
    non-negative; if any is negative, refuse (step 8). They should be integers; if they are not, warn
    and go on.
  - There is no annotation of genes or cells. The executor is not told what the dataset is.
- **Parameters**, given by name with the input:
  - `seed`: the random seed, an integer. Every step of the toolkit that takes a seed must be given it.
  - `threads`: the number of threads the toolkit may use, default `4`.
  - `resolution_grid`: the resolutions at which the graph is clustered again in step 6; must be used
    as given.
  - `n_clusters_grid`: used in place of `resolution_grid` by a clustering method that takes the number
    of clusters and has no resolution.
  - `n_pcs_written`: the number of components written to `pca.csv` and `pca_loadings.csv`, default
    `50`. It does not change how many are passed on to step 5.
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
dataset names or constants chosen for a dataset, must not read anything but the inputs it is given,
and must not compute a measure of agreement with any reference.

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
log-transforms the counts divided by it. The size factors are to remove differences in sequencing
depth between cells, so that a cell's scaled counts do not rise or fall with its depth. The scale, the
pseudocount and the base of the logarithm are the implementation's own choices.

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

Seed the method with `seed`. Report the components and their loadings, the ones passed on to step 5
first, and how many are passed on. If the implementation computes fewer than `n_pcs_written`, take the
remaining ones, as far as the numbers of cells and genes allow, from a second PCA of the same values
and genes, use them for nothing else, and record that as a departure.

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

Write `result.yaml` and the tables to the directory for the results. Cells are identified by barcode
and features by the id in `counts`. Compute no measure of agreement with any reference.

`result.yaml` holds the keys below. A refused run holds `outcome` and `observation`, may hold
`warnings`, and holds none of the others:

- `outcome`: `completed`, or `refused` when any count is negative. A run that stops on an error
  writes no `result.yaml`.
- `observation`: one sentence saying what was found, or why the run was refused.
- `warnings`: a list with one entry for each condition in Materials that says to warn and was not
  met, empty if there are none. Messages from the toolkit itself, such as notes on deprecated
  functions, do not go here; they may be kept in a file of their own.
- `n_cells_in`, `n_cells_kept`, `n_features_kept`, `n_hvg` and `n_clusters`, as integers.
- `grid_parameter`: `resolution` or `n_clusters`.
- `n_pcs_computed`, the number the implementation computes for its own use, and `n_pcs_used`, the
  number passed on to step 5.
- `software`: a mapping of the toolkit and the packages it used to their versions.
- `departures`: a list of the departures from this protocol, empty if there are none. A departure is
  something Materials or a step asks for that was done otherwise or not at all, or anything a step
  says to record as one. A choice that a step leaves to the implementation is not a departure.
- One key per table, named after the file without `.csv`, as in `cells: {path: cells.csv}`.

The tables are CSV files, under these rules:

- The header is exactly the columns listed below, in that order, with no others.
- A missing value is an empty cell, never `NA`, `NaN` or another word.
- `qc_pass` and `hvg` are written `true` or `false`, in lower case.
- When the toolkit cannot produce a table, omit the file and its key in `result.yaml`, and say so in
  `departures`. Do not write an empty table in its place.

| File | Columns | Note |
|---|---|---|
| `cells.csv` | `cell`, `qc_pass`, `size_factor`, `cluster` | One row per input cell, including cells that failed step 1, whose `size_factor` and `cluster` are empty. `cluster` is the clustering at the defaults. |
| `clusters_grid.csv` | `cell`, then one column per grid value, named by the value | Kept cells only. A value is written with all the digits given in the grid, as a plain decimal number without an exponent or trailing zeros: `0.0121736`, `0.00001`, or `3` and not `3.0`. |
| `features.csv` | `feature`, `mean`, `variance`, `hvg`, `hvg_rank` | One row per input feature. Mean and variance over the kept cells of the values that feature selection works on, on its own scale: normalized values, or counts where the toolkit selects on counts, as Seurat does. Both are empty for a feature that was not kept. `hvg_rank` is empty for a feature that was not selected. |
| `pca.csv` | `cell`, `PC1`... | Kept cells only. The first `n_pcs_used` columns are the components passed on to step 5; `n_pcs_written` columns in all, or `n_pcs_used` if that is larger, or fewer only where the numbers of cells and genes do not allow that many (step 4) |
| `pca_loadings.csv` | `feature`, `PC1`... | The selected genes; the same components as `pca.csv` |
| `neighbors.csv` | `cell`, `rank`, `neighbor` | The neighbours behind the graph that was clustered |
| `markers.csv` | `group`, `feature`, `rank`, `effect`, `effect_name`, `p_value` | `p_value` empty where the toolkit has none |

The graph kept in step 6 is saved in the same directory, in the toolkit's own format. Other files, such
as timings, may be written too. None of these is part of the result.

## Notes

- How the four ports carry out some steps. These are choices the protocol allows, not departures:
  - Seurat and scanpy have no default cell filter, so step 1 keeps every cell there. The thresholds
    in their tutorials were chosen by eye for one dataset.
  - The classic port's quality control has no mitochondrial or spike-in term, since the inputs carry
    no annotation.
  - The classic port's default clustering (walktrap) has no resolution; its grid is a cut of the
    walktrap hierarchy at each value of `n_clusters_grid`.
  - scrapper and the classic port read the 10x file with `HDF5Array::TENxMatrix()`, since their
    packages have no reader for it.
- Known departures, recorded in `departures` in `result.yaml` when they occur:
  - scrapper's `analyze.se()` does not return its graph; the port rebuilds it with the same call
    and records a departure if the rebuilt graph does not reproduce the default clustering.
  - scrapper and the classic port do not return the neighbours behind their graphs; `neighbors.csv`
    comes from a separate search with the same settings.
  - Seurat's `FindAllMarkers()` returns only genes past its default thresholds, so a cluster can have
    fewer than `markers_top_n` rows.
  - scrapper computes fewer components than the default `n_pcs_written`; the rest of `pca.csv` comes
    from a second PCA.
- Runs take seconds to minutes with 4 cores and under 16 GB. Marker detection in Seurat without the
  optional presto package took minutes on a few hundred cells.

## History & Reviews

### Version 0.4.1 (2026-12-24)

#### Changes
- Clearer text for steps 2 and 8, after four ports were run against 0.4.0. No port's analysis changes.
  A result written for 0.4.0 may need its booleans, grid column names, `warnings` and `departures` changed.
- Step 2 says what the size factors are for, and that the scale, the pseudocount and the base of the
  logarithm are free.
- `qc_pass` and `hvg` are `true` or `false`, in lower case. 0.4.0 did not say, and ports in R and
  Python wrote them differently.
- The columns of `clusters_grid.csv` are named by the value as a plain decimal number, without an
  exponent or trailing zeros.
- `warnings` is for the conditions in Materials, not for messages from the toolkit, and a refused run
  may have it.
- A choice that a step allows is not a departure. The Notes now list the two apart.

#### Reviews
*No reviews yet.*

### Version 0.4.0 (2026-12-23)

#### Changes
- The results follow the result contract of the agent protocol standard. What each analysis step
  passes on to the next is unchanged.
- The input, the parameters and the directory for the results are given by whoever runs the protocol,
  in place of the fixed paths `/inputs` and `/out`.
- `outcome` is `completed` or `refused`: a negative count is refused. `failed` is removed, and a run
  that stops on an error writes no `result.yaml`.
- `result.yaml` names each table. The protocol's own `run.yaml` is removed: package versions and
  departures move to `software` and `departures` in `result.yaml`; the seed, threads, timings and
  libraries belong to the record of the run.
- Step 8 says what a table holds where there is no value (an empty cell), that its header is exactly
  the columns listed, and what to do when a toolkit cannot produce a table.
- `pca.csv` and `pca_loadings.csv` hold `n_pcs_written` components, 50 by default, those passed on
  first. They held only the ones passed on. An implementation that computes fewer adds the rest from
  a second PCA (step 4).
- Step 8 says that the mean and variance in `features.csv` are of counts where the toolkit selects
  features on counts.

#### Reviews
*No reviews yet.*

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
