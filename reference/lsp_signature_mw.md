# Spatial signatures in moving window

Calculates the co-occurrence vector (cove) spatial signature in a moving
window based on a provided categorical raster and a window matrix.

## Usage

``` r
lsp_signature_mw(
  x,
  window,
  neighbourhood = 4,
  ordered = FALSE,
  normalization = "pdf",
  classes = NULL,
  threshold = 1,
  ...
)
```

## Arguments

- x:

  Single-layer `SpatRaster` with integer class codes.

- window:

  Numeric matrix with an odd number of rows and columns. Use one
  positive value for included cells and zero or `NA` elsewhere. Circular
  masks from
  [`terra::focalMat()`](https://rspatial.github.io/terra/reference/focalMat.html)
  can be used directly.

- neighbourhood:

  The number of directions in which cell adjacencies are considered as
  neighbours: 4 (rook's case) or 8 (queen's case). The default is 4.

- ordered:

  The type of pairs considered. Either "ordered" (TRUE) or "unordered"
  (FALSE). The default is FALSE.

- normalization:

  Should the output vector be normalized? Either "none" or "pdf". The
  "pdf" option normalizes a vector to sum to one. The default is "pdf".

- classes:

  Which classes (categories) should be analyzed? The default is NULL,
  which means that the classes are calculated directly from the input
  data and all of them are used in the calculations. When comparing
  rasters, supply the same class codes in the same order.

- threshold:

  Maximum fraction of missing cells allowed in the window (0 to 1).
  Masked positions are excluded. Outside the raster, cells are missing
  by default. A missing focal cell always returns `NA`. With no valid
  pairs, `"pdf"` returns `NA` and `"none"` returns zero counts.

- ...:

  Additional argument to
  [`terra::focalCpp()`](https://rspatial.github.io/terra/reference/focalCpp.html)

## Value

A SpatRaster with the spatial signatures of each cell in many layers.

## Examples

``` r
library(terra)
r = rast(matrix(c(rep(1, 23), rep(NA, 3), rep(2, 23)), ncol = 7))
plot(r)

w = matrix(1, 3, 3)
result = lsp_signature_mw(x = r, window = w)
result
#> class       : SpatRaster
#> size        : 7, 7, 3  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 7, 0, 7  (xmin, xmax, ymin, ymax)
#> coord. ref. : 
#> source(s)   : memory
#> names       : lyr1,     lyr2, lyr3
#> min values  :    0,        0,    0
#> max values  :    1, 0.285714,    1
```
