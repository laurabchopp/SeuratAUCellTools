# Run AUCell rankings on a Seurat object

Builds AUCell gene-expression rankings from a Seurat assay/layer and
stores them in `object@misc`. This function supports Seurat v5 split
layers by building rankings separately for each matching layer instead
of requiring `JoinLayers()`.

## Usage

``` r
RunAUcellRankings(
  object,
  assay = NULL,
  layer = "data",
  slot_name = NULL,
  overwrite = FALSE,
  plotStats = TRUE,
  nCores = NULL,
  verbose = TRUE
)
```

## Arguments

- object:

  A Seurat object.

- assay:

  Assay to use. If NULL, uses SCT if present, otherwise the default
  assay. Can also be a character vector, e.g. `c("SCT", "RNA")`, to
  precompute rankings for multiple assays.

- layer:

  Layer to use. Default is `"data"`.

- slot_name:

  Name of the `object@misc` slot used to store rankings. If NULL, a name
  is generated automatically from assay and layer.

- overwrite:

  Logical. Whether to overwrite existing rankings.

- plotStats:

  Logical. Passed to
  [`AUCell::AUCell_buildRankings()`](https://rdrr.io/pkg/AUCell/man/AUCell_buildRankings.html).

- nCores:

  Deprecated/ignored. Kept only for backward compatibility.

- verbose:

  Logical. Whether to print progress messages.

## Value

A Seurat object with AUCell rankings stored in `object@misc`.

## Details

This function can be used with either SCT or RNA assays, for example:

`RunAUcellRankings(object, assay = "SCT", layer = "data")`

or

`RunAUcellRankings(object, assay = "RNA", layer = "data")`

or

`RunAUcellRankings(object, assay = "RNA", layer = "counts")`.
