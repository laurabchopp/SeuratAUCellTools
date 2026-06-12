# Add AUCell module scores to Seurat metadata

Calculates AUCell AUC scores for one or more gene sets and adds the
scores to `object@meta.data`. If AUCell rankings are already stored in
`object@misc`, they are reused. Otherwise, the function can compute them
automatically.

## Usage

``` r
AddAUmodule(
  object,
  genelist,
  name = "AUCell",
  assay = NULL,
  layer = "data",
  rankings_slot = NULL,
  compute_rankings_if_missing = TRUE,
  plotStats = FALSE,
  nCores = NULL,
  aucMaxRank = NULL,
  aucMaxRankFrac = 0.05,
  minGenes = 1,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object.

- genelist:

  A character vector of genes, or a named list of gene vectors.

- name:

  Prefix/name for metadata columns.

- assay:

  Assay used for rankings. If NULL, uses SCT if present, otherwise the
  default assay.

- layer:

  Layer used for rankings. Default is `"data"`.

- rankings_slot:

  Name of the `object@misc` slot containing AUCell rankings. If NULL,
  generated automatically from assay and layer.

- compute_rankings_if_missing:

  Logical. Whether to compute rankings if missing.

- plotStats:

  Logical. Passed to
  [`AUCell::AUCell_buildRankings()`](https://rdrr.io/pkg/AUCell/man/AUCell_buildRankings.html)
  if rankings need to be generated.

- nCores:

  Deprecated/ignored. Kept only for backward compatibility.

- aucMaxRank:

  Maximum rank used by
  [`AUCell::AUCell_calcAUC()`](https://rdrr.io/pkg/AUCell/man/AUCell_calcAUC.html).

- aucMaxRankFrac:

  Fraction of genes to use for `aucMaxRank` if `aucMaxRank` is NULL.

- minGenes:

  Minimum number of detected genes required for a gene set.

- verbose:

  Logical. Whether to print progress messages.

## Value

A Seurat object with AUCell scores added to metadata.

## Details

This function works with SCT or RNA assays. Use the same assay/layer
that was used for [`RunAUcellRankings()`](RunAUcellRankings.md).
