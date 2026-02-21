# Tests for process_beads_batch and process_beads_multi progress messages

test_that("process_beads_batch emits progress for >= 100 beads", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 150)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)
  myRCTD <- choose_sigma_c(myRCTD)

  set_likelihood_vars(myRCTD@internal_vars$Q_mat, myRCTD@internal_vars$X_vals)
  cell_type_info <- myRCTD@cell_type_info$renorm

  messages <- capture_messages(
    process_beads_batch(
      cell_type_info, myRCTD@internal_vars$gene_list_reg,
      myRCTD@spatialRNA,
      class_df = myRCTD@internal_vars$class_df,
      constrain = FALSE, MAX_CORES = 1,
      MIN.CHANGE = myRCTD@config$MIN_CHANGE_REG,
      CONFIDENCE_THRESHOLD = myRCTD@config$CONFIDENCE_THRESHOLD,
      DOUBLET_THRESHOLD = myRCTD@config$DOUBLET_THRESHOLD
    )
  )
  msg_text <- paste(messages, collapse = "")

  expect_match(msg_text, "process_beads_batch: finished 100/", fixed = TRUE)
})

test_that("process_beads_batch returns valid results in sequential mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial(n_pixels = 20)
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)
  myRCTD <- choose_sigma_c(myRCTD)

  set_likelihood_vars(myRCTD@internal_vars$Q_mat, myRCTD@internal_vars$X_vals)
  cell_type_info <- myRCTD@cell_type_info$renorm

  results <- process_beads_batch(
    cell_type_info, myRCTD@internal_vars$gene_list_reg,
    myRCTD@spatialRNA,
    class_df = myRCTD@internal_vars$class_df,
    constrain = FALSE, MAX_CORES = 1,
    MIN.CHANGE = myRCTD@config$MIN_CHANGE_REG,
    CONFIDENCE_THRESHOLD = myRCTD@config$CONFIDENCE_THRESHOLD,
    DOUBLET_THRESHOLD = myRCTD@config$DOUBLET_THRESHOLD
  )

  n_pixels <- ncol(myRCTD@spatialRNA@counts)
  expect_type(results, "list")
  expect_length(results, n_pixels)

  # Each result should have the expected doublet-mode fields
  for (r in results) {
    expect_true("all_weights" %in% names(r))
    expect_true("spot_class" %in% names(r))
    expect_true("first_type" %in% names(r))
    expect_true("second_type" %in% names(r))
    expect_true("doublet_weights" %in% names(r))
    expect_true(r$first_type %in% cell_type_info[[2]])
    expect_true(r$second_type %in% cell_type_info[[2]])
  }
})
