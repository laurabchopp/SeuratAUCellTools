# Resolve Seurat assay layers

Internal helper function for resolving exact or split Seurat v5 layers.

## Usage

``` r
.ResolveSeuratLayers(object, assay, layer = "data")
```

## Arguments

- object:

  A Seurat object.

- assay:

  Assay name.

- layer:

  Layer name.

## Value

A character vector of resolved layer names.
