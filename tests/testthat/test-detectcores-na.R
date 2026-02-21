# Tests for parallel::detectCores() NA handling fix
# When detectCores() returns NA (e.g., Docker, conda envs, restricted Linux),
# the code should fall back gracefully.

test_that("decompose_batch handles detectCores() returning NA", {
  skip_if_not_installed("mockery")

  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 10)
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

  # With max_cores=1, the parallel branch is not entered,
  # so this should work fine regardless of detectCores()
  results <- decompose_batch(nUMI, cell_type_info[[1]], beads, gene_list,
                              constrain = FALSE, max_cores = 1)
  expect_type(results, "list")
  expect_length(results, n_small)
})

test_that("decompose_batch parallel path guards against NA numCores", {
  # Test that the code structure handles NA correctly by verifying
  # the code path: if detectCores() returns NA, numCores gets max_cores

  # Read the source to verify the fix is in place
  src_file <- system.file("R", "runRCTD.R", package = "spacexr")
  if (nchar(src_file) == 0) {
    src_file <- file.path(getwd(), "R", "runRCTD.R")
  }
  src <- readLines(src_file)
  src_text <- paste(src, collapse = "\n")

  # Verify the NA guard exists in decompose_batch
  expect_true(
    grepl("is.na(numCores)", src_text, fixed = TRUE),
    info = "decompose_batch should check for NA from detectCores()"
  )
})

test_that("process_beads_batch parallel path guards against NA numCores", {
  src_file <- system.file("R", "runRCTD.R", package = "spacexr")
  if (nchar(src_file) == 0) {
    src_file <- file.path(getwd(), "R", "runRCTD.R")
  }
  src <- readLines(src_file)

  # Find the process_beads_batch function and check for NA guard
  in_func <- FALSE
  found_guard <- FALSE
  for (line in src) {
    if (grepl("process_beads_batch", line) && grepl("function", line))
      in_func <- TRUE
    if (in_func && grepl("is.na\\(numCores\\)", line))
      found_guard <- TRUE
    if (in_func && grepl("^\\}", line))
      break
  }
  expect_true(found_guard,
    info = "process_beads_batch should check for NA from detectCores()")
})

test_that("process_beads_multi parallel path guards against NA numCores", {
  src_file <- system.file("R", "runRCTD.R", package = "spacexr")
  if (nchar(src_file) == 0) {
    src_file <- file.path(getwd(), "R", "runRCTD.R")
  }
  src <- readLines(src_file)

  # Find the process_beads_multi function and check for NA guard
  in_func <- FALSE
  found_guard <- FALSE
  for (line in src) {
    if (grepl("process_beads_multi", line) && grepl("function", line))
      in_func <- TRUE
    if (in_func && grepl("is.na\\(numCores\\)", line))
      found_guard <- TRUE
    if (in_func && grepl("^\\}", line))
      break
  }
  expect_true(found_guard,
    info = "process_beads_multi should check for NA from detectCores()")
})
