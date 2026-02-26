# Integration tests for the full run.RCTD pipeline
# These tests verify the pipeline produces valid results end-to-end

test_that("run.RCTD completes in doublet mode with test data", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 20)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  result <- run.RCTD(myRCTD, doublet_mode = "doublet")

  # Verify RCTD object structure

  expect_s4_class(result, "RCTD")
  expect_true(!is.null(result@results))
  expect_true("results_df" %in% names(result@results))
  expect_true("weights" %in% names(result@results))
  expect_true("weights_doublet" %in% names(result@results))

  # Verify results_df has expected columns
  results_df <- result@results$results_df
  expect_true("spot_class" %in% colnames(results_df))
  expect_true("first_type" %in% colnames(results_df))
  expect_true("second_type" %in% colnames(results_df))

  # Verify spot_class values are valid
  valid_classes <- c("reject", "singlet", "doublet_certain", "doublet_uncertain")
  expect_true(all(as.character(results_df$spot_class) %in% valid_classes))

  # Verify weights have correct dimensions
  n_pixels <- ncol(result@spatialRNA@counts)
  n_cell_types <- result@cell_type_info$renorm[[3]]
  expect_equal(nrow(result@results$weights), n_pixels)
  expect_equal(ncol(result@results$weights), n_cell_types)

  # Verify internal vars are set
  expect_true(!is.null(result@internal_vars$sigma))
  expect_true(result@internal_vars$sigma > 0)
  expect_true(result@internal_vars$cell_types_assigned)
  expect_equal(result@config$RCTDmode, "doublet")
})

test_that("run.RCTD completes in full mode with test data", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 20)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  result <- run.RCTD(myRCTD, doublet_mode = "full")

  expect_s4_class(result, "RCTD")
  expect_true("weights" %in% names(result@results))

  # Verify weights dimensions
  n_pixels <- ncol(result@spatialRNA@counts)
  n_cell_types <- result@cell_type_info$renorm[[3]]
  weights <- result@results$weights
  expect_equal(nrow(weights), n_pixels)
  expect_equal(ncol(weights), n_cell_types)

  # All weights should be non-negative
  expect_true(all(weights >= -1e-10))  # small tolerance for numerical precision
  expect_equal(result@config$RCTDmode, "full")
})

test_that("run.RCTD completes in multi mode with test data", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 20)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  result <- run.RCTD(myRCTD, doublet_mode = "multi")

  expect_s4_class(result, "RCTD")
  # In multi mode, results is a list of per-pixel results
  expect_type(result@results, "list")
  expect_equal(result@config$RCTDmode, "multi")

  # Check that each result has expected fields
  n_pixels <- ncol(result@spatialRNA@counts)
  expect_length(result@results, n_pixels)
  for (r in result@results) {
    expect_true("all_weights" %in% names(r))
    expect_true("cell_type_list" %in% names(r))
    expect_true("conf_list" %in% names(r))
    expect_true("sub_weights" %in% names(r))
  }
})

test_that("run.RCTD produces all expected messages in order", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 20)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  messages <- capture_messages(run.RCTD(myRCTD, doublet_mode = "doublet"))
  msg_text <- paste(messages, collapse = "")

  # Verify messages appear in order
  pos_step1 <- regexpr("step 1/3 - fitBulk", msg_text, fixed = TRUE)
  pos_bulk <- regexpr("fitBulk: decomposing bulk", msg_text, fixed = TRUE)
  pos_step2 <- regexpr("step 2/3 - choose_sigma_c", msg_text, fixed = TRUE)
  pos_sigma <- regexpr("chooseSigma: using initial Q_mat", msg_text, fixed = TRUE)
  pos_epoch <- regexpr("choose_sigma_c: epoch", msg_text, fixed = TRUE)
  pos_step3 <- regexpr("step 3/3 - fitPixels", msg_text, fixed = TRUE)
  pos_pixels <- regexpr("fitPixels: running RCTD", msg_text, fixed = TRUE)

  expect_true(pos_step1 > 0, info = "step 1/3 message should be present")
  expect_true(pos_bulk > 0, info = "fitBulk message should be present")
  expect_true(pos_step2 > 0, info = "step 2/3 message should be present")
  expect_true(pos_sigma > 0, info = "chooseSigma message should be present")
  expect_true(pos_epoch > 0, info = "epoch message should be present")
  expect_true(pos_step3 > 0, info = "step 3/3 message should be present")
  expect_true(pos_pixels > 0, info = "fitPixels message should be present")

  # Verify ordering
  expect_true(pos_step1 < pos_step2, info = "step 1 before step 2")
  expect_true(pos_step2 < pos_step3, info = "step 2 before step 3")
  expect_true(pos_bulk < pos_step2, info = "fitBulk before step 2")
  expect_true(pos_sigma < pos_step3, info = "chooseSigma before step 3")
})
