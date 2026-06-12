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
