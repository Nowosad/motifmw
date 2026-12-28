# motifmw

**motifmw** calculates a co-occurrence vector for each cell of a
categorical raster. Each output layer gives the proportion or count of
one class pair in the surrounding window.

## Installation

You can install the development version of the package with:

``` r
# install.packages("remotes")
remotes::install_github("Nowosad/motifmw")
```

## Example

``` r
library(motifmw)
library(terra)
#> terra 1.7.69
r = rast(matrix(c(rep(1, 23), rep(NA, 3), rep(2, 23)), ncol = 7))
plot(r)
```

![](reference/figures/README-unnamed-chunk-2-1.png)

``` r
w = matrix(1, 3, 3)
result = lsp_signature_mw(x = r, window = w)
result
#> class       : SpatRaster 
#> dimensions  : 7, 7, 3  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 7, 0, 7  (xmin, xmax, ymin, ymax)
#> coord. ref. :  
#> source(s)   : memory
#> names       : lyr1,      lyr2, lyr3 
#> min values  :    0, 0.0000000,    0 
#> max values  :    1, 0.2857143,    1
plot(result)
```

![](reference/figures/README-unnamed-chunk-2-2.png)

For a circular window, pass the mask from
[`terra::focalMat()`](https://rspatial.github.io/terra/reference/focalMat.html)
directly. Set `threshold = 0` to keep only windows with no missing cells
inside the circle.

``` r
circle = focalMat(r, d = 1, type = "circle")
result_circle = lsp_signature_mw(r, circle, threshold = 0)
```

## Extended example

An extended example shows [how to compare spatial patterns using moving
window
approach](https://jakubnowosad.com/motifmw/articles/Introduction.html).
