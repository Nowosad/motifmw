r = terra::rast(matrix(c(rep(1, 4), NA, rep(2, 4)), ncol = 3))
# plot(r)

# square window
sw = matrix(1, 3, 3)

# circle window
cw = terra::focalMat(r, 1, type = "circle")
cw[cw > 0] = 1
cw[cw == 0] = NA

# calc
r_sw = lsp_signature_mw(r, sw)
r_cw = lsp_signature_mw(r, cw)

test_that("square window works", {
  interactions_12 = terra::as.data.frame(r_sw)[[2]]
  expect_equal(c(0, 0.25, 0.5, 0.25, 0.25, 0.5, 0.25, 0), interactions_12)
  expect_equal(c(1, 1, 1), terra::global(r_sw, fun = "isNA")[[1]])
})

test_that("circle window works", {
  interactions_12 = terra::as.data.frame(r_cw)[[2]]
  expect_equal(c(0, 0.5, 0.5, 0, 0, 0.5, 0.5, 0), interactions_12)
  expect_equal(c(1, 1, 1), terra::global(r_cw, fun = "isNA")[[1]])
})

test_that("circular masks preserve zero-coded categories", {
  x = terra::as.factor(r - 1)
  result = lsp_signature_mw(x, terra::focalMat(x, 1, type = "circle"))
  expect_equal(terra::values(result), terra::values(r_cw))
})

test_that("multilayer rasters are rejected", {
  expect_error(lsp_signature_mw(c(r, r), sw), "single-layer")
})

test_that("threshold counts missing cells and edges inside the mask", {
  at_limit = lsp_signature_mw(r, cw, threshold = 2/5)
  below = lsp_signature_mw(r, cw, threshold = 0.39)
  expect_equal(terra::values(at_limit), terra::values(r_cw))
  expect_true(all(is.na(terra::values(below))))
})

test_that("an isolated cell has zero counts and no probability distribution", {
  x = terra::rast(matrix(NA_real_, 3, 3))
  x[5] = 1
  expect_true(is.na(terra::values(lsp_signature_mw(x, sw))[5]))
  expect_equal(terra::values(lsp_signature_mw(x, sw, normalization = "none"))[5], 0)
})
