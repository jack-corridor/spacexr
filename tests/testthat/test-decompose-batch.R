# Tests for decompose_batch progress messages and detectCores NA fix

test_that("decompose_batch emits progress for >= 100 beads in sequential mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 150)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)

  # Set up likelihood vars needed by decompose_batch
  Q_mat_all <- get_Q_all()
  X_vals <- readRDS(system.file("extdata", "Qmat/X_vals.rds", package = "spacexr"))
  set_likelihood_vars(Q_mat_all[["100"]], X_vals)

  cell_type_info <- myRCTD@cell_type_info$renorm
  gene_list <- myRCTD@internal_vars$gene_list_reg
  beads <- t(as.matrix(myRCTD@spatialRNA@counts[gene_list, ]))
  nUMI <- myRCTD@spatialRNA@nUMI

  messages <- capture_messages(
    decompose_batch(nUMI, cell_type_info[[1]], beads, gene_list,
                    constrain = FALSE, max_cores = 1)
  )
  msg_text <- paste(messages, collapse = "")

  expect_match(msg_text, "decompose_batch: finished 100/", fixed = TRUE)
})

test_that("decompose_batch suppresses progress for < 100 beads", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 50)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)

  Q_mat_all <- get_Q_all()
  X_vals <- readRDS(system.file("extdata", "Qmat/X_vals.rds", package = "spacexr"))
  set_likelihood_vars(Q_mat_all[["100"]], X_vals)

  cell_type_info <- myRCTD@cell_type_info$renorm
  gene_list <- myRCTD@internal_vars$gene_list_reg
  # Use a small number of beads
  n_small <- min(20, ncol(myRCTD@spatialRNA@counts))
  pixel_subset <- colnames(myRCTD@spatialRNA@counts)[seq_len(n_small)]
  beads <- t(as.matrix(myRCTD@spatialRNA@counts[gene_list, pixel_subset]))
  nUMI <- myRCTD@spatialRNA@nUMI[pixel_subset]

  messages <- capture_messages(
    decompose_batch(nUMI, cell_type_info[[1]], beads, gene_list,
                    constrain = FALSE, max_cores = 1)
  )
  msg_text <- paste(messages, collapse = "")

  # Should NOT contain decompose_batch progress messages for < 100 beads
  expect_false(grepl("decompose_batch: finished", msg_text, fixed = TRUE))
})

test_that("decompose_batch returns correct structure in sequential mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 20)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)

  Q_mat_all <- get_Q_all()
  X_vals <- readRDS(system.file("extdata", "Qmat/X_vals.rds", package = "spacexr"))
  set_likelihood_vars(Q_mat_all[["100"]], X_vals)

  cell_type_info <- myRCTD@cell_type_info$renorm
  gene_list <- myRCTD@internal_vars$gene_list_reg
  n_small <- min(5, ncol(myRCTD@spatialRNA@counts))
  pixel_subset <- colnames(myRCTD@spatialRNA@counts)[seq_len(n_small)]
  beads <- t(as.matrix(myRCTD@spatialRNA@counts[gene_list, pixel_subset]))
  nUMI <- myRCTD@spatialRNA@nUMI[pixel_subset]

  results <- decompose_batch(nUMI, cell_type_info[[1]], beads, gene_list,
                              constrain = FALSE, max_cores = 1)

  # Should return a list with one entry per bead
  expect_type(results, "list")
  expect_length(results, n_small)

  # Each result should have weights and converged
  for (r in results) {
    expect_true("weights" %in% names(r))
    expect_true("converged" %in% names(r))
    expect_type(r$weights, "double")
    expect_type(r$converged, "logical")
    expect_length(r$weights, cell_type_info[[3]])
  }
})
