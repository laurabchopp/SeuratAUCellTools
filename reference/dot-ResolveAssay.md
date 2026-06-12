# Resolve assay name

Internal helper. If assay is NULL, prefer SCT if present, otherwise use
SeuratObject::DefaultAssay().

## Usage

``` r
.ResolveAssay(object, assay = NULL)
```

## Arguments

- object:

  A Seurat object.

- assay:

  Assay name or NULL.

## Value

Character assay name.
