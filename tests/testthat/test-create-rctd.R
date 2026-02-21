# Tests for create.RCTD object construction

test_that("create.RCTD creates valid RCTD object in normal mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1)

  expect_s4_class(myRCTD, "RCTD")
  expect_s4_class(myRCTD@spatialRNA, "SpatialRNA")
  expect_s4_class(myRCTD@reference, "Reference")

  # Config should be set
  expect_equal(myRCTD@config$max_cores, 1)
  expect_true(!is.null(myRCTD@config$N_epoch))
  expect_true(!is.null(myRCTD@config$N_fit))

  # Internal vars should be set
  expect_true(length(myRCTD@internal_vars$gene_list_reg) > 0)
  expect_true(length(myRCTD@internal_vars$gene_list_bulk) > 0)
  expect_false(myRCTD@internal_vars$cell_types_assigned)
})

test_that("create.RCTD creates valid RCTD object in test mode", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  expect_s4_class(myRCTD, "RCTD")

  # Test mode should set specific config values
  expect_equal(myRCTD@config$max_cores, 1)
  expect_equal(myRCTD@config$N_epoch, 1)
  expect_equal(myRCTD@config$N_fit, 50)
  expect_equal(myRCTD@config$MIN_CHANGE_BULK, 1)
})

test_that("create.RCTD test_mode overrides max_cores", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()

  # Even if user passes max_cores = 4, test_mode should override to 1
  myRCTD <- create.RCTD(spatial, reference, max_cores = 4, test_mode = TRUE)
  expect_equal(myRCTD@config$max_cores, 1)
})

test_that("create.RCTD cell_type_info is computed correctly", {
  reference <- create_test_reference()
  spatial <- create_test_spatial()
  myRCTD <- create.RCTD(spatial, reference, max_cores = 1, test_mode = TRUE)

  info <- myRCTD@cell_type_info$info
  expect_type(info, "list")
  expect_length(info, 3)

  # info[[1]] is the cell type means matrix
  expect_true(is.data.frame(info[[1]]) || is.matrix(info[[1]]))
  # info[[2]] is the cell type names
  expect_type(info[[2]], "character")
  # info[[3]] is the number of cell types
  expect_equal(info[[3]], length(info[[2]]))
})
