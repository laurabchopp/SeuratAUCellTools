# SeuratAUCellTools: AUCell Module Scoring for Seurat Objects

## Overview

`SeuratAUCellTools` provides Seurat-style helper functions for
calculating AUCell-based gene set enrichment scores on Seurat objects.

The package is designed to:

- work with both `SCT` and `RNA` assays,
- support Seurat v5 layers,
- avoid memory-intensive
  [`JoinLayers()`](https://satijalab.github.io/seurat-object/reference/SplitLayers.html)
  calls when possible,
- store AUCell rankings inside the Seurat object,
- reuse stored rankings for repeated module scoring,
- add AUCell scores directly to `object@meta.data`.

The two main functions are:

``` r
RunAUcellRankings()
AddAUmodule()
```

[`RunAUcellRankings()`](../reference/RunAUcellRankings.md) builds and
stores AUCell rankings.

[`AddAUmodule()`](../reference/AddAUmodule.md) calculates AUCell AUC
scores for one or more gene sets and adds them as Seurat metadata
columns.

## Installation

``` r
devtools::install_github("laurabchopp/SeuratAUCellTools")
```

Load the package:

``` r
library(Seurat)
library(SeuratAUCellTools)
```

`AUCell` is a Bioconductor package. If needed, install it with:

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install("AUCell")
```

## Basic workflow

The recommended workflow is:

1.  Define one or more gene sets.
2.  Run AUCell rankings once.
3.  Reuse those rankings to score one or more gene signatures.

Example:

``` r
IFNgenesets <- list(
  IFNg = IFNg_signature,
  IFNa = IFNa_signature
)

object <- RunAUcellRankings(
  object = object,
  assay = "SCT",
  layer = "data"
)

object <- AddAUmodule(
  object = object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  assay = "SCT",
  layer = "data"
)
```

This adds metadata columns such as:

``` r
AUCell_IFN_IFNg
AUCell_IFN_IFNa
```

These can be visualized using standard Seurat functions:

``` r
FeaturePlot(object, features = c("AUCell_IFN_IFNg", "AUCell_IFN_IFNa"))

VlnPlot(object, features = c("AUCell_IFN_IFNg", "AUCell_IFN_IFNa"))
```

## Function 1: `RunAUcellRankings()`

### Purpose

[`RunAUcellRankings()`](../reference/RunAUcellRankings.md) builds AUCell
rankings from a selected Seurat assay and layer.

The rankings are stored inside the Seurat object under `object@misc`.

This allows the slow ranking step to be performed once and reused for
multiple gene signatures.

### Usage

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data"
)
```

For RNA:

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "data"
)
```

For RNA counts:

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "counts"
)
```

### Arguments

#### `object`

A Seurat object.

Example:

``` r
object <- RunAUcellRankings(object)
```

#### `assay`

The Seurat assay to use for AUCell ranking.

Common options are:

``` r
assay = "SCT"
assay = "RNA"
```

If `assay = NULL`, the function will preferentially use the `SCT` assay
if present. Otherwise, it will use the Seurat default assay.

Example:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT"
)
```

You can also precompute rankings for multiple assays:

``` r
object <- RunAUcellRankings(
  object,
  assay = c("SCT", "RNA"),
  layer = "data"
)
```

This stores separate rankings for each assay.

#### `layer`

The assay layer to use.

Common options are:

``` r
layer = "data"
layer = "counts"
```

For most workflows, use:

``` r
layer = "data"
```

For RNA count-based ranking, use:

``` r
layer = "counts"
```

For SCT, `layer = "data"` is generally recommended.

Avoid using `scale.data` unless you specifically know you want that
behavior, because `scale.data` may be dense and may contain only
variable features.

Example:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data"
)
```

#### `slot_name`

Name of the `object@misc` slot where rankings will be stored.

If `slot_name = NULL`, a slot name is generated automatically from the
assay and layer.

For example:

``` r
assay = "SCT", layer = "data"
```

creates:

``` r
object@misc$AUCell_rankings_SCT_data
```

and:

``` r
assay = "RNA", layer = "counts"
```

creates:

``` r
object@misc$AUCell_rankings_RNA_counts
```

You can also specify a custom slot name:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data",
  slot_name = "my_custom_rankings"
)
```

#### `overwrite`

Controls whether existing rankings should be replaced.

Default:

``` r
overwrite = FALSE
```

If rankings already exist and `overwrite = FALSE`, the function stops to
avoid accidentally replacing previous results.

Use:

``` r
overwrite = TRUE
```

to recompute rankings.

Example:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data",
  overwrite = TRUE
)
```

Recompute rankings after major object changes such as:

- subsetting cells,
- merging objects,
- changing assay data,
- changing gene names,
- re-normalizing the object.

#### `plotStats`

Passed to
[`AUCell::AUCell_buildRankings()`](https://rdrr.io/pkg/AUCell/man/AUCell_buildRankings.html).

Default:

``` r
plotStats = TRUE
```

When `TRUE`, AUCell may generate diagnostic ranking statistics plots.

Use:

``` r
plotStats = FALSE
```

to suppress plots.

Example:

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "data",
  plotStats = FALSE
)
```

#### `nCores`

This argument is retained for backward compatibility but is no longer
passed to
[`AUCell::AUCell_buildRankings()`](https://rdrr.io/pkg/AUCell/man/AUCell_buildRankings.html).

Recent versions of AUCell no longer use `nCores` in
`AUCell_buildRankings()`, and passing it produces a warning:

``` r
nCores is no longer used. It will be deprecated in the next AUCell version.
```

Therefore, `SeuratAUCellTools` ignores this argument.

Old code such as:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data",
  nCores = 4
)
```

will still run, but `nCores` has no effect.

#### `verbose`

Controls progress messages.

Default:

``` r
verbose = TRUE
```

Use:

``` r
verbose = FALSE
```

for quieter output.

Example:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data",
  verbose = FALSE
)
```

## Function 2: `AddAUmodule()`

### Purpose

[`AddAUmodule()`](../reference/AddAUmodule.md) calculates AUCell AUC
scores for one or more gene sets and adds the results to the Seurat
object’s metadata.

If rankings already exist in `object@misc`, they are reused.

If rankings are missing, the function can compute them automatically.

### Usage

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  assay = "SCT",
  layer = "data"
)
```

## Arguments

#### `object`

A Seurat object.

Example:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN"
)
```

#### `genelist`

A character vector of genes or a named list of gene vectors.

For a single gene set:

``` r
IFNg_signature <- c("IFNG", "STAT1", "CXCL10", "IRF1")

object <- AddAUmodule(
  object,
  genelist = IFNg_signature,
  name = "AUCell_IFNg"
)
```

This adds one metadata column:

``` r
AUCell_IFNg
```

For multiple gene sets:

``` r
IFNgenesets <- list(
  IFNg = IFNg_signature,
  IFNa = IFNa_signature
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN"
)
```

This adds:

``` r
AUCell_IFN_IFNg
AUCell_IFN_IFNa
```

If the list is unnamed, generic names are assigned:

``` r
Module1
Module2
Module3
```

#### `name`

The metadata column name or prefix.

For a single gene set:

``` r
name = "AUCell_IFNg"
```

creates:

``` r
object@meta.data$AUCell_IFNg
```

For multiple gene sets:

``` r
name = "AUCell_IFN"
```

with gene sets named `IFNg` and `IFNa` creates:

``` r
object@meta.data$AUCell_IFN_IFNg
object@meta.data$AUCell_IFN_IFNa
```

#### `assay`

The assay whose rankings should be used.

Common options:

``` r
assay = "SCT"
assay = "RNA"
```

Use the same assay that was used in
[`RunAUcellRankings()`](../reference/RunAUcellRankings.md).

Example:

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "data"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_RNA",
  assay = "RNA",
  layer = "data"
)
```

#### `layer`

The layer whose rankings should be used.

Common options:

``` r
layer = "data"
layer = "counts"
```

Use the same layer used in
[`RunAUcellRankings()`](../reference/RunAUcellRankings.md).

Example:

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "counts"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_counts",
  assay = "RNA",
  layer = "counts"
)
```

#### `rankings_slot`

The `object@misc` slot containing AUCell rankings.

If `rankings_slot = NULL`, the slot name is generated automatically from
`assay` and `layer`.

For example:

``` r
assay = "SCT", layer = "data"
```

uses:

``` r
object@misc$AUCell_rankings_SCT_data
```

and:

``` r
assay = "RNA", layer = "data"
```

uses:

``` r
object@misc$AUCell_rankings_RNA_data
```

If you used a custom slot name in
[`RunAUcellRankings()`](../reference/RunAUcellRankings.md), use the same
name in [`AddAUmodule()`](../reference/AddAUmodule.md):

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data",
  slot_name = "custom_SCT_rankings"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  rankings_slot = "custom_SCT_rankings"
)
```

#### `compute_rankings_if_missing`

Controls whether rankings are generated automatically if missing.

Default:

``` r
compute_rankings_if_missing = TRUE
```

If rankings are missing, [`AddAUmodule()`](../reference/AddAUmodule.md)
will run [`RunAUcellRankings()`](../reference/RunAUcellRankings.md) for
you.

Example:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  assay = "SCT",
  layer = "data",
  compute_rankings_if_missing = TRUE
)
```

To require precomputed rankings, use:

``` r
compute_rankings_if_missing = FALSE
```

Example:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  assay = "SCT",
  layer = "data",
  compute_rankings_if_missing = FALSE
)
```

This will stop with an error if rankings are missing.

#### `plotStats`

Used only if rankings need to be computed automatically.

Default:

``` r
plotStats = FALSE
```

Example:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  plotStats = FALSE
)
```

#### `nCores`

Retained for backward compatibility but ignored.

Recent AUCell versions no longer use `nCores` in
`AUCell_buildRankings()`. Therefore, this package does not pass `nCores`
to AUCell.

#### `aucMaxRank`

Maximum rank used by
[`AUCell::AUCell_calcAUC()`](https://rdrr.io/pkg/AUCell/man/AUCell_calcAUC.html).

By default:

``` r
aucMaxRank = NULL
```

When `NULL`, the function calculates `aucMaxRank` from `aucMaxRankFrac`.

You can specify a fixed value:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  aucMaxRank = 1000
)
```

#### `aucMaxRankFrac`

Fraction of genes used to calculate `aucMaxRank` when
`aucMaxRank = NULL`.

Default:

``` r
aucMaxRankFrac = 0.05
```

This means the top 5% of ranked genes are used.

For example, if a layer has 20,000 genes:

``` r
aucMaxRank = ceiling(0.05 * 20000)
```

which gives:

``` r
1000
```

To use the top 10%:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  aucMaxRankFrac = 0.10
)
```

#### `minGenes`

Minimum number of genes from a signature that must be present in the
selected assay/layer.

Default:

``` r
minGenes = 1
```

If a gene set has fewer than `minGenes` detected genes, it is skipped
for that layer.

Example:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  minGenes = 5
)
```

This requires at least five genes from each signature to be present.

#### `verbose`

Controls progress messages.

Default:

``` r
verbose = TRUE
```

Use:

``` r
verbose = FALSE
```

to suppress most messages.

Example:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  verbose = FALSE
)
```

## Working with SCT and RNA assays

### SCT example

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_SCT",
  assay = "SCT",
  layer = "data"
)
```

This uses:

``` r
object@misc$AUCell_rankings_SCT_data
```

and creates metadata columns such as:

``` r
AUCell_IFN_SCT_IFNg
AUCell_IFN_SCT_IFNa
```

### RNA example

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "data"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_RNA",
  assay = "RNA",
  layer = "data"
)
```

This uses:

``` r
object@misc$AUCell_rankings_RNA_data
```

and creates metadata columns such as:

``` r
AUCell_IFN_RNA_IFNg
AUCell_IFN_RNA_IFNa
```

### RNA counts example

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "counts"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_counts",
  assay = "RNA",
  layer = "counts"
)
```

## Working with Seurat v5 split layers

Seurat v5 objects may contain split layers such as:

``` r
data.sample1
data.sample2
data.sample3
```

Instead of requiring:

``` r
JoinLayers()
```

[`RunAUcellRankings()`](../reference/RunAUcellRankings.md) detects
matching split layers and builds rankings separately for each layer.

For example:

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "data"
)
```

If the assay contains:

``` r
data.sample1
data.sample2
```

the function will rank each layer separately.

This avoids creating one large joined matrix and can reduce memory
usage.

## Stored results

### AUCell rankings

Rankings are stored in `object@misc`.

For SCT data:

``` r
object@misc$AUCell_rankings_SCT_data
```

For RNA data:

``` r
object@misc$AUCell_rankings_RNA_data
```

For RNA counts:

``` r
object@misc$AUCell_rankings_RNA_counts
```

Each stored rankings object contains:

``` r
assay
requested_layer
actual_layers
rankings_by_layer
```

### Genes used and missing genes

After running [`AddAUmodule()`](../reference/AddAUmodule.md), genes used
and missing genes are stored in `object@misc`.

The slot names include the score name, assay, and layer.

For example:

``` r
object@misc$AUCell_IFN_SCT_data_genes_used
object@misc$AUCell_IFN_SCT_data_missing_genes
```

These can be useful for troubleshooting gene symbol mismatches.

## Choosing assay and layer

### Recommended defaults

For many SCTransform workflows:

``` r
assay = "SCT"
layer = "data"
```

For log-normalized RNA workflows:

``` r
assay = "RNA"
layer = "data"
```

For raw count ranking:

``` r
assay = "RNA"
layer = "counts"
```

### Avoiding `scale.data`

In general, avoid:

``` r
layer = "scale.data"
```

unless you specifically intend to rank scaled values.

Reasons:

- `scale.data` may contain only variable genes.
- It is often dense.
- It may be much larger in memory.
- Negative scaled values may not be ideal for rank-based enrichment
  depending on the analysis goal.

## Recomputing rankings

Stored rankings are tied to the cells, genes, assay, and layer used when
they were created.

Recompute rankings after major object changes:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data",
  overwrite = TRUE
)
```

Recompute after:

- subsetting cells,
- merging Seurat objects,
- changing assays,
- renormalizing,
- modifying gene names,
- replacing assay data.

## Common workflows

### Score IFN signatures using SCT

``` r
IFNgenesets <- list(
  IFNg = IFNg_signature,
  IFNa = IFNa_signature
)

object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_SCT",
  assay = "SCT",
  layer = "data"
)
```

### Score IFN signatures using RNA

``` r
object <- RunAUcellRankings(
  object,
  assay = "RNA",
  layer = "data"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_RNA",
  assay = "RNA",
  layer = "data"
)
```

### Compare SCT and RNA AUCell scores

``` r
object <- RunAUcellRankings(
  object,
  assay = c("SCT", "RNA"),
  layer = "data"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_SCT",
  assay = "SCT",
  layer = "data"
)

object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN_RNA",
  assay = "RNA",
  layer = "data"
)
```

Then visualize:

``` r
FeaturePlot(
  object,
  features = c("AUCell_IFN_SCT_IFNg", "AUCell_IFN_RNA_IFNg")
)
```

## Troubleshooting

### Rankings are missing

If you see an error or warning about missing rankings, run:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data"
)
```

Or allow [`AddAUmodule()`](../reference/AddAUmodule.md) to calculate
rankings automatically:

``` r
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  compute_rankings_if_missing = TRUE
)
```

### Too few genes found

If a signature produces all `NA` values or warnings about too few genes,
check whether the gene symbols match the rownames of your assay.

``` r
head(rownames(object[["SCT"]]))
```

You can inspect missing genes:

``` r
object@misc$AUCell_IFN_SCT_data_missing_genes
```

Common issues include:

- human vs mouse gene symbols,
- uppercase/lowercase mismatch,
- Ensembl IDs vs gene symbols,
- genes absent from the selected assay,
- using `scale.data`, which may include only variable genes.

### Stored rankings do not contain all current cells

If the object was subset or modified after rankings were computed,
rerun:

``` r
object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data",
  overwrite = TRUE
)
```

## Summary

`SeuratAUCellTools` provides a Seurat-style interface for AUCell
scoring.

Use:

``` r
RunAUcellRankings()
```

to build and store rankings once.

Use:

``` r
AddAUmodule()
```

to score one or more gene sets and add the results to Seurat metadata.

The package supports both `SCT` and `RNA` assays, works with Seurat v5
split layers, and avoids unnecessary
[`JoinLayers()`](https://satijalab.github.io/seurat-object/reference/SplitLayers.html)
calls.
