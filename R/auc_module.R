#' Resolve Seurat assay layers
#'
#' Internal helper function for resolving exact or split Seurat v5 layers.
#'
#' @param object A Seurat object.
#' @param assay Assay name.
#' @param layer Layer name.
#'
#' @return A character vector of resolved layer names.
#'
#' @keywords internal
.ResolveSeuratLayers <- function(
    object,
    assay = "SCT",
    layer = "data"
) {
  requireNamespace("SeuratObject", quietly = TRUE)

  if (!assay %in% names(object@assays)) {
    stop("Assay '", assay, "' not found in the Seurat object.")
  }

  available_layers <- SeuratObject::Layers(object[[assay]])

  if (length(available_layers) == 0) {
    stop("No layers found for assay '", assay, "'.")
  }

  if (layer %in% available_layers) {
    return(layer)
  }

  split_layer_pattern <- paste0("^", layer, "\\.")
  split_layers <- grep(split_layer_pattern, available_layers, value = TRUE)

  if (length(split_layers) > 0) {
    message(
      "Layer '", layer, "' was not found as a single layer, but split layers were found:\n",
      paste(split_layers, collapse = ", "), "\n",
      "AUCell rankings will be built separately for each layer without JoinLayers()."
    )
    return(split_layers)
  }

  stop(
    "Layer '", layer, "' was not found in assay '", assay, "'.\n",
    "Available layers are:\n",
    paste(available_layers, collapse = ", ")
  )
}


#' Extract a Seurat layer matrix
#'
#' Internal helper function for extracting an assay layer from a Seurat object.
#'
#' @param object A Seurat object.
#' @param assay Assay name.
#' @param layer Layer name.
#'
#' @return Expression matrix.
#'
#' @keywords internal
.GetSeuratLayerMatrix <- function(
    object,
    assay = "SCT",
    layer
) {
  requireNamespace("SeuratObject", quietly = TRUE)

  expr_mat <- SeuratObject::LayerData(
    object = object[[assay]],
    layer = layer
  )

  if (is.null(rownames(expr_mat))) {
    stop("Extracted matrix from layer '", layer, "' has no rownames.")
  }

  if (is.null(colnames(expr_mat))) {
    stop("Extracted matrix from layer '", layer, "' has no colnames.")
  }

  return(expr_mat)
}


#' Run AUCell rankings on a Seurat object
#'
#' Builds AUCell gene-expression rankings from a Seurat assay/layer and stores
#' them in `object@misc`. This function supports Seurat v5 split layers by
#' building rankings separately for each matching layer instead of requiring
#' `JoinLayers()`.
#'
#' @param object A Seurat object.
#' @param assay Assay to use. Default is `"SCT"`.
#' @param layer Layer to use. Default is `"data"`.
#' @param nCores Number of cores to use for AUCell.
#' @param plotStats Logical. Passed to `AUCell::AUCell_buildRankings()`.
#' @param slot_name Name of the `object@misc` slot used to store rankings.
#' @param overwrite Logical. Whether to overwrite existing rankings.
#' @param verbose Logical. Whether to print progress messages.
#'
#' @return A Seurat object with AUCell rankings stored in `object@misc`.
#'
#' @export
RunAUcellRankings <- function(
    object,
    assay = "SCT",
    layer = "data",
    nCores = 4,
    plotStats = TRUE,
    slot_name = "AUCell_rankings_SCT",
    overwrite = FALSE,
    verbose = TRUE
) {
  requireNamespace("AUCell", quietly = TRUE)
  requireNamespace("SeuratObject", quietly = TRUE)

  if (!is.null(object@misc[[slot_name]]) && !overwrite) {
    stop(
      "AUCell rankings already exist in object@misc[['", slot_name, "']]. ",
      "Use overwrite = TRUE if you want to recompute them."
    )
  }

  layer_names <- .ResolveSeuratLayers(
    object = object,
    assay = assay,
    layer = layer
  )

  rankings_by_layer <- list()

  for (lyr in layer_names) {
    if (verbose) {
      message("Building AUCell rankings for assay='", assay, "', layer='", lyr, "'")
    }

    expr_mat <- .GetSeuratLayerMatrix(
      object = object,
      assay = assay,
      layer = lyr
    )

    rankings <- AUCell::AUCell_buildRankings(
      exprMat = expr_mat,
      nCores = nCores,
      plotStats = plotStats
    )

    rankings_by_layer[[lyr]] <- list(
      rankings = rankings,
      genes = rownames(expr_mat),
      cells = colnames(expr_mat),
      n_genes = nrow(expr_mat),
      n_cells = ncol(expr_mat)
    )

    rm(expr_mat)
    gc()
  }

  object@misc[[slot_name]] <- list(
    assay = assay,
    requested_layer = layer,
    actual_layers = layer_names,
    rankings_by_layer = rankings_by_layer
  )

  return(object)
}


#' Add AUCell module scores to Seurat metadata
#'
#' Calculates AUCell AUC scores for one or more gene sets and adds them to
#' `object@meta.data`. If AUCell rankings are already stored in `object@misc`,
#' they are reused. Otherwise, the function can compute them automatically.
#'
#' @param object A Seurat object.
#' @param genelist A character vector of genes, or a named list of gene vectors.
#' @param name Prefix/name for metadata columns.
#' @param assay Assay used for rankings. Default is `"SCT"`.
#' @param layer Layer used for rankings. Default is `"data"`.
#' @param nCores Number of cores to use if rankings need to be built.
#' @param plotStats Logical. Passed to `AUCell::AUCell_buildRankings()` if needed.
#' @param aucMaxRank Maximum rank used by `AUCell::AUCell_calcAUC()`.
#' @param aucMaxRankFrac Fraction of genes to use for `aucMaxRank` if `aucMaxRank` is `NULL`.
#' @param minGenes Minimum number of detected genes required for a gene set.
#' @param rankings_slot Name of the `object@misc` slot containing AUCell rankings.
#' @param compute_rankings_if_missing Logical. Whether to compute rankings if missing.
#' @param verbose Logical. Whether to print progress messages.
#'
#' @return A Seurat object with AUCell scores added to metadata.
#'
#' @export
AddAUmodule <- function(
    object,
    genelist,
    name = "AUCell",
    assay = "SCT",
    layer = "data",
    nCores = 4,
    plotStats = FALSE,
    aucMaxRank = NULL,
    aucMaxRankFrac = 0.05,
    minGenes = 1,
    rankings_slot = "AUCell_rankings_SCT",
    compute_rankings_if_missing = TRUE,
    verbose = TRUE
) {
  requireNamespace("AUCell", quietly = TRUE)
  requireNamespace("Seurat", quietly = TRUE)

  if (is.character(genelist)) {
    genelist <- list(Module1 = genelist)
  }

  if (!is.list(genelist)) {
    stop("genelist must be either a character vector or a named list of character vectors.")
  }

  if (is.null(names(genelist))) {
    names(genelist) <- paste0("Module", seq_along(genelist))
  }

  empty_names <- names(genelist) == ""
  names(genelist)[empty_names] <- paste0("Module", which(empty_names))

  names(genelist) <- make.unique(names(genelist))

  if (length(genelist) == 1) {
    score_colnames <- name
  } else {
    score_colnames <- paste0(name, "_", names(genelist))
  }

  rankings_info <- object@misc[[rankings_slot]]

  if (is.null(rankings_info)) {
    msg <- paste0(
      "No AUCell rankings found in object@misc[['", rankings_slot, "']]. "
    )

    if (compute_rankings_if_missing) {
      warning(
        msg,
        "Running RunAUcellRankings() now using assay='", assay,
        "', layer='", layer, "'. ",
        "For faster repeated use, run RunAUcellRankings() first."
      )

      object <- RunAUcellRankings(
        object = object,
        assay = assay,
        layer = layer,
        nCores = nCores,
        plotStats = plotStats,
        slot_name = rankings_slot,
        overwrite = TRUE,
        verbose = verbose
      )

      rankings_info <- object@misc[[rankings_slot]]
    } else {
      stop(
        msg,
        "Run RunAUcellRankings(object, assay = '", assay, "', layer = '", layer,
        "') first, or set compute_rankings_if_missing = TRUE."
      )
    }
  }

  if (!is.null(rankings_info$assay) && rankings_info$assay != assay) {
    warning(
      "Stored AUCell rankings were generated from assay '",
      rankings_info$assay,
      "', but AddAUmodule() was called with assay '",
      assay,
      "'. Using the stored rankings anyway."
    )
  }

  if (!is.null(rankings_info$requested_layer) && rankings_info$requested_layer != layer) {
    warning(
      "Stored AUCell rankings were generated from requested layer '",
      rankings_info$requested_layer,
      "', but AddAUmodule() was called with layer '",
      layer,
      "'. Using the stored rankings anyway."
    )
  }

  rankings_by_layer <- rankings_info$rankings_by_layer

  if (is.null(rankings_by_layer) || length(rankings_by_layer) == 0) {
    stop("Stored AUCell rankings are malformed or empty.")
  }

  ranked_cells <- unique(unlist(lapply(rankings_by_layer, function(x) x$cells)))
  missing_cells <- setdiff(colnames(object), ranked_cells)

  if (length(missing_cells) > 0) {
    stop(
      "The stored AUCell rankings do not contain all cells currently in the Seurat object. ",
      "This can happen if the object was changed, merged, or subset before rankings were computed. ",
      "Please rerun RunAUcellRankings(object, overwrite = TRUE)."
    )
  }

  if (is.null(aucMaxRank)) {
    min_n_genes <- min(vapply(rankings_by_layer, function(x) x$n_genes, numeric(1)))
    aucMaxRank <- ceiling(aucMaxRankFrac * min_n_genes)
  }

  if (verbose) {
    message("Using aucMaxRank = ", aucMaxRank)
  }

  auc_metadata <- matrix(
    NA_real_,
    nrow = ncol(object),
    ncol = length(score_colnames),
    dimnames = list(colnames(object), score_colnames)
  )

  genes_used_by_layer <- list()
  missing_genes_by_layer <- list()

  for (lyr in names(rankings_by_layer)) {
    if (verbose) {
      message("Calculating AUCell scores for layer='", lyr, "'")
    }

    layer_info <- rankings_by_layer[[lyr]]
    genes_present <- layer_info$genes

    genelist_filtered <- lapply(genelist, function(gs) {
      unique(intersect(gs, genes_present))
    })

    missing_genes <- lapply(genelist, function(gs) {
      setdiff(gs, genes_present)
    })

    keep_sets <- lengths(genelist_filtered) >= minGenes

    genes_used_by_layer[[lyr]] <- genelist_filtered
    missing_genes_by_layer[[lyr]] <- missing_genes

    if (!all(keep_sets)) {
      warning(
        "In layer '", lyr, "', dropping gene sets with fewer than ",
        minGenes,
        " detected genes: ",
        paste(names(genelist_filtered)[!keep_sets], collapse = ", ")
      )
    }

    if (!any(keep_sets)) {
      next
    }

    if (verbose) {
      message("Genes detected per module in layer='", lyr, "':")
      print(sapply(genelist_filtered[keep_sets], length))
    }

    auc_scores <- AUCell::AUCell_calcAUC(
      geneSets = genelist_filtered[keep_sets],
      rankings = layer_info$rankings,
      aucMaxRank = min(aucMaxRank, layer_info$n_genes)
    )

    auc_matrix <- AUCell::getAUC(auc_scores)
    auc_df <- as.data.frame(t(auc_matrix))

    if (length(genelist) == 1) {
      colnames(auc_df) <- name
    } else {
      colnames(auc_df) <- paste0(name, "_", colnames(auc_df))
    }

    common_cells <- intersect(rownames(auc_df), rownames(auc_metadata))
    common_cols <- intersect(colnames(auc_df), colnames(auc_metadata))

    auc_metadata[common_cells, common_cols] <- as.matrix(
      auc_df[common_cells, common_cols, drop = FALSE]
    )
  }

  auc_metadata <- as.data.frame(auc_metadata)

  object <- Seurat::AddMetaData(
    object = object,
    metadata = auc_metadata
  )

  object@misc[[paste0(name, "_missing_genes")]] <- missing_genes_by_layer
  object@misc[[paste0(name, "_genes_used")]] <- genes_used_by_layer

  all_na_cols <- colnames(auc_metadata)[colSums(!is.na(auc_metadata)) == 0]

  if (length(all_na_cols) > 0) {
    warning(
      "The following AUCell metadata columns are entirely NA: ",
      paste(all_na_cols, collapse = ", "),
      ". This usually means too few signature genes were found in the SCT assay/layer."
    )
  }

  return(object)
}
