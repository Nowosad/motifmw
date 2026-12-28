#' Spatial signatures in moving window
#'
#' Calculates the co-occurrence vector (cove) spatial signature in a moving window based on a provided categorical raster and a window matrix.
#'
#' @param x SpatRaster
#' @param window Moving window matrix.
#' @param neighbourhood The number of directions in which cell adjacencies are considered as neighbours: 4 (rook's case) or 8 (queen's case). The default is 4.
#' @param ordered The type of pairs considered. Either "ordered" (TRUE) or "unordered" (FALSE). The default is FALSE.
#' @param normalization Should the output vector be normalized? Either "none" or "pdf". The "pdf" option normalizes a vector to sum to one. The default is "pdf".
#' @param classes Which classes (categories) should be analyzed? The default is NULL, which means that the classes are calculated directly from the input data and all of them are used in the calculations.
#' @param ... Additional argument to [terra::focalCpp()]
#'
#' @return A SpatRaster with the spatial signatures of each cell in many layers.
#' @export
#'
#' @examples
#' library(terra)
#' r = rast(matrix(c(rep(1, 23), rep(NA, 3), rep(2, 23)), ncol = 7))
#' plot(r)
#' w = matrix(1, 3, 3)
#' result = lsp_signature_mw(x = r, window = w)
#' result
lsp_signature_mw = function(x, window, neighbourhood = 4, ordered = FALSE, normalization = "pdf", classes = NULL, ...){
  # prepare arguments
  if (terra::nlyr(x) != 1) stop("`x` must be a single-layer SpatRaster.", call. = FALSE)
  normalization = match.arg(normalization, c("pdf", "none"))
  directions = as.matrix(neighbourhood)
  if (terra::is.factor(x)) levels(x) = NULL
  if (is.null(classes)) classes = terra::unique(x)[[1]]
  if (!is.numeric(classes) || any(!is.finite(classes) | classes != trunc(classes))) {
    stop("`classes` must contain integer class codes.", call. = FALSE)
  }
  # prepare window
  if (!is.matrix(window) || !is.numeric(window) || any(dim(window) %% 2 == 0)) {
    stop("`window` must be a numeric matrix with odd dimensions.", call. = FALSE)
  }
  window[is.na(window)] = 0
  weights = unique(window[window != 0])
  if (length(weights) != 1 || !is.finite(weights) || weights <= 0) {
    stop("Use one positive value for included cells and zero or NA elsewhere.", call. = FALSE)
  }
  # run the code
  terra::focalCpp(x = x, w = dim(window), fun = mw_cove_terra, raster_window = window,
                  directions = directions, classes = classes, ordered = ordered,
                  normalization = normalization, ...)
}
