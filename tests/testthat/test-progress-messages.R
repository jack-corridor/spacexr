# Tests for progress messages added to fix issue #254
# (run.RCTD appearing stuck due to lack of progress output)

test_that("run.RCTD emits step-level progress messages", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  messages <- capture_messages(run.RCTD(myRCTD, doublet_mode = "doublet"))
  msg_text <- paste(messages, collapse = "")

  expect_match(msg_text, "run.RCTD: step 1/3 - fitBulk", fixed = TRUE)
  expect_match(msg_text, "run.RCTD: step 2/3 - choose_sigma_c", fixed = TRUE)
  expect_match(msg_text, "run.RCTD: step 3/3 - fitPixels", fixed = TRUE)
})

test_that("run.RCTD rejects invalid doublet_mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  expect_error(
    run.RCTD(myRCTD, doublet_mode = "invalid"),
    "is not a valid choice"
  )
})

test_that("fitBulk emits its message", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  messages <- capture_messages(fitBulk(myRCTD))
  msg_text <- paste(messages, collapse = "")

  expect_match(msg_text, "fitBulk: decomposing bulk", fixed = TRUE)
})

test_that("choose_sigma_c emits epoch progress messages", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)

  messages <- capture_messages(choose_sigma_c(myRCTD))
  msg_text <- paste(messages, collapse = "")

  expect_match(msg_text, "chooseSigma: using initial Q_mat with sigma =", fixed = TRUE)
  expect_match(msg_text, "choose_sigma_c: epoch 1/", fixed = TRUE)
  expect_match(msg_text, "decomposing", fixed = TRUE)
  expect_match(msg_text, "pixels", fixed = TRUE)
  expect_match(msg_text, "Likelihood value:", fixed = TRUE)
  expect_match(msg_text, "Sigma value:", fixed = TRUE)
})

test_that("fitPixels emits startup message in doublet mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)
  myRCTD <- choose_sigma_c(myRCTD)

  messages <- capture_messages(fitPixels(myRCTD, doublet_mode = "doublet"))
  msg_text <- paste(messages, collapse = "")

  expect_match(msg_text, "fitPixels: running RCTD in 'doublet' mode", fixed = TRUE)
  expect_match(msg_text, "pixels with", fixed = TRUE)
  expect_match(msg_text, "core(s)", fixed = TRUE)
})

test_that("fitPixels emits startup message in full mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)
  myRCTD <- choose_sigma_c(myRCTD)

  messages <- capture_messages(fitPixels(myRCTD, doublet_mode = "full"))
  msg_text <- paste(messages, collapse = "")

  expect_match(msg_text, "fitPixels: running RCTD in 'full' mode", fixed = TRUE)
})

test_that("fitPixels rejects invalid doublet_mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)
  myRCTD <- fitBulk(myRCTD)
  myRCTD <- choose_sigma_c(myRCTD)

  expect_error(
    fitPixels(myRCTD, doublet_mode = "invalid"),
    "is not a valid choice"
  )
})
