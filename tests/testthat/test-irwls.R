# Tests for IRWLS solver and helper functions

test_that("solveIRWLS.weights converges for well-conditioned input", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 10)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)

  Q_mat_all <- get_Q_all()
  X_vals <- readRDS(system.file("extdata", "Qmat/X_vals.rds", package = "spacexr"))
  set_likelihood_vars(Q_mat_all[["100"]], X_vals)

  cell_type_info <- myRCTD@cell_type_info$renorm
  gene_list <- myRCTD@internal_vars$gene_list_reg
  pixel <- colnames(myRCTD@spatialRNA@counts)[1]
  S <- data.matrix(cell_type_info[[1]][gene_list, ] * myRCTD@spatialRNA@nUMI[pixel])
  B <- myRCTD@spatialRNA@counts[gene_list, pixel]
  B <- as.numeric(B)
  nUMI <- myRCTD@spatialRNA@nUMI[pixel]

  result <- solveIRWLS.weights(S, B, nUMI, OLS = FALSE, constrain = FALSE,
                                n.iter = 50, MIN_CHANGE = 0.001)

  expect_true("weights" %in% names(result))
  expect_true("converged" %in% names(result))
  expect_type(result$weights, "double")
  expect_length(result$weights, cell_type_info[[3]])
  # Weights should be named
  expect_false(is.null(names(result$weights)))
})

test_that("solveIRWLS.weights OLS mode returns immediately", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 10)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)

  Q_mat_all <- get_Q_all()
  X_vals <- readRDS(system.file("extdata", "Qmat/X_vals.rds", package = "spacexr"))
  set_likelihood_vars(Q_mat_all[["100"]], X_vals)

  cell_type_info <- myRCTD@cell_type_info$renorm
  gene_list <- myRCTD@internal_vars$gene_list_reg
  pixel <- colnames(myRCTD@spatialRNA@counts)[1]
  S <- data.matrix(cell_type_info[[1]][gene_list, ] * myRCTD@spatialRNA@nUMI[pixel])
  B <- as.numeric(myRCTD@spatialRNA@counts[gene_list, pixel])
  nUMI <- myRCTD@spatialRNA@nUMI[pixel]

  result <- solveIRWLS.weights(S, B, nUMI, OLS = TRUE, constrain = FALSE)

  expect_true(result$converged)
  expect_type(result$weights, "double")
  expect_length(result$weights, cell_type_info[[3]])
})

test_that("decompose_full returns weights and convergence status", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 10)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)

  Q_mat_all <- get_Q_all()
  X_vals <- readRDS(system.file("extdata", "Qmat/X_vals.rds", package = "spacexr"))
  set_likelihood_vars(Q_mat_all[["100"]], X_vals)

  cell_type_info <- myRCTD@cell_type_info$renorm
  gene_list <- myRCTD@internal_vars$gene_list_reg
  pixel <- colnames(myRCTD@spatialRNA@counts)[1]
  S <- data.matrix(cell_type_info[[1]][gene_list, ] * myRCTD@spatialRNA@nUMI[pixel])
  B <- as.numeric(myRCTD@spatialRNA@counts[gene_list, pixel])
  nUMI <- myRCTD@spatialRNA@nUMI[pixel]

  result <- decompose_full(S, nUMI, B, constrain = FALSE)

  expect_true("weights" %in% names(result))
  expect_true("converged" %in% names(result))
  expect_type(result$weights, "double")
  expect_type(result$converged, "logical")
})

test_that("set_likelihood_vars sets global variables correctly", {
  Q_mat_all <- get_Q_all()
  X_vals <- readRDS(system.file("extdata", "Qmat/X_vals.rds", package = "spacexr"))

  set_likelihood_vars(Q_mat_all[["100"]], X_vals)

  # These should be set as global variables
  expect_true(exists("Q_mat", envir = globalenv()))
  expect_true(exists("X_vals", envir = globalenv()))
  expect_true(exists("K_val", envir = globalenv()))
  expect_true(exists("SQ_mat", envir = globalenv()))
  expect_true(exists("N_X", envir = globalenv()))

  # K_val should be positive
  expect_true(get("K_val", envir = globalenv()) > 0)
})
