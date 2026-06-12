## SeuratAUCellTools
SeuratAUCellTools is a simple R package to compute and store AUC rankings from AUCell (Aibar. et al. (2016) AUCell: Analysis of 'gene set' activity in single-cell RNA-seq data) on a Seurat object. It also includes a function to add an AUC calculated gene module score. 

## Installation

Install from GitHub using `remotes`:

```r
install.packages("remotes")
remotes::install_github("laurabchopp/SeuratAUCellTools")
```


Load the package:

```r
library(SeuratAUCellTools)
```

## Dependencies

`SeuratAUCellTools` depends on:

- `Seurat`
- `SeuratObject`
- `AUCell`


## Example: AUCell scoring in Seurat

```r

object <- RunAUcellRankings(
  object,
  assay = "SCT",
  layer = "data"
)

# Generate desired gene list
# IFNg_signature <- c('GENE1', 'GENE2', ...)
# IFNa_signature <- c('GENE1', 'GENE2', ...)

IFNgenesets <- list(
  IFNg = IFNg_signature,
  IFNa = IFNa_signature
)

# To add module scores for multpile gene lists at a time. Will store them individually as meta data with prefix derived from name assigned.
object <- AddAUmodule(
  object,
  genelist = IFNgenesets,
  name = "AUCell_IFN",
  assay = "SCT",
  layer = "data"
)

# To add module scores for  single gene list
object <- AddAUmodule(
  object,
  genelist = IFNg_signature,
  name = "AUCell_IFNg",
  assay = "SCT",
  layer = "data"
)
```
