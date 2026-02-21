# Helper functions for creating test fixtures

#' Create a minimal Reference object for testing
#' @param n_genes Number of genes
#' @param n_cells_per_type Number of cells per cell type
#' @param cell_type_names Character vector of cell type names
#' @return A Reference object
create_test_reference <- function(n_genes = 50, n_cells_per_type = 30,
                                   cell_type_names = c("TypeA", "TypeB", "TypeC")) {
  n_cell_types <- length(cell_type_names)
  n_cells <- n_cell_types * n_cells_per_type
  gene_names <- paste0("Gene", seq_len(n_genes))
  cell_names <- paste0("Cell", seq_len(n_cells))

  set.seed(42)
  # Create count matrix with cell-type-specific patterns
  counts_mat <- matrix(0L, nrow = n_genes, ncol = n_cells)
  rownames(counts_mat) <- gene_names
  colnames(counts_mat) <- cell_names

  for (i in seq_along(cell_type_names)) {
    col_start <- (i - 1) * n_cells_per_type + 1
    col_end <- i * n_cells_per_type
    # Base expression for all genes
    counts_mat[, col_start:col_end] <- rpois(n_genes * n_cells_per_type, lambda = 5)
    # Marker genes for this cell type (higher expression)
    marker_start <- (i - 1) * floor(n_genes / n_cell_types) + 1
    marker_end <- min(i * floor(n_genes / n_cell_types), n_genes)
    counts_mat[marker_start:marker_end, col_start:col_end] <-
      rpois(length(marker_start:marker_end) * n_cells_per_type, lambda = 50)
  }

  counts_sparse <- as(counts_mat, "dgCMatrix")

  cell_types <- factor(rep(cell_type_names, each = n_cells_per_type))
  names(cell_types) <- cell_names

  nUMI <- colSums(counts_sparse)
  names(nUMI) <- cell_names

  Reference(counts_sparse, cell_types, nUMI, min_UMI = 1)
}

#' Create a minimal SpatialRNA object for testing
#' @param n_genes Number of genes (should match reference)
#' @param n_pixels Number of spatial pixels
#' @param gene_names Character vector of gene names (should overlap with reference)
#' @return A SpatialRNA object
create_test_spatial <- function(n_genes = 50, n_pixels = 100,
                                 gene_names = paste0("Gene", seq_len(n_genes))) {
  pixel_names <- paste0("Pixel", seq_len(n_pixels))

  set.seed(123)
  # Create spatial counts
  counts_mat <- matrix(rpois(n_genes * n_pixels, lambda = 10), nrow = n_genes)
  rownames(counts_mat) <- gene_names
  colnames(counts_mat) <- pixel_names
  counts_sparse <- as(counts_mat, "dgCMatrix")

  # Create coordinates
  coords <- data.frame(
    x = runif(n_pixels, 0, 100),
    y = runif(n_pixels, 0, 100)
  )
  rownames(coords) <- pixel_names

  nUMI <- colSums(counts_sparse)
  names(nUMI) <- pixel_names

  SpatialRNA(coords, counts_sparse, nUMI)
}
