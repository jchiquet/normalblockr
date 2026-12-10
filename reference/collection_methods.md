# Methods for a Collection of Normal-Block Models

The usual methods of stats and base R for a collection of models fitted
by
[`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md)
(see
[normal_block_collections](https://jchiquet.github.io/normalblockr/reference/normal_block_collections.md)).

## Usage

``` r
# S3 method for class 'NormalBlockCollection'
logLik(object, ...)

# S3 method for class 'NormalBlockCollection'
BIC(object, ...)

# S3 method for class 'NormalBlockCollection'
plot(x, ...)

# S3 method for class 'NormalBlockCollection'
print(x, ...)

# S3 method for class 'NormalBlockCollection'
summary(object, ...)

# S3 method for class 'summary.NormalBlockCollection'
print(x, ...)
```

## Arguments

- object, x:

  a collection of models fitted by
  [`normal_block()`](https://jchiquet.github.io/normalblockr/reference/normal_block.md);
  for `print.summary.NormalBlockCollection()`, the output of
  [`summary()`](https://rdrr.io/r/base/summary.html).

- ...:

  for [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  `criteria` (the criteria to plot, among `"deviance"`, `"ICL"`, `"BIC"`
  and `"EBIC"`) for a collection over q or a path of penalties, plus
  `log.x` for the latter; `criterion` (a single one) and `n_intervals`
  for a collection over both. Not used by the other methods.

## Value

- [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html): a vector with one value
  per model.

- [`summary()`](https://rdrr.io/r/base/summary.html): an object of class
  `summary.NormalBlockCollection`.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html): `x` or the
  [ggplot2::ggplot](https://ggplot2.tidyverse.org/reference/ggplot.html)
  object, invisibly.

## Details

- [`logLik()`](https://rdrr.io/r/stats/logLik.html),
  [`BIC()`](https://rdrr.io/r/stats/AIC.html): the values of every model
  of the collection.

- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html): the values
  explored and the table of criteria.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html): the criteria
  against q or the penalty, with a dashed line at the model selected by
  each; a heatmap for a collection over both.

## Examples

``` r
ex   <- generate_normal_block_var_data(n = 50, p = 20, d = 1, q = 3)
data <- NormalBlockData$new(ex$Y, ex$X)
fits <- normal_block(data, blocks = 2:5, control = NB_control(verbose = FALSE))
fits
#> A collection of diagonal normal-block-var models over q 
#> ===========================================================================
#>   4 model(s) explored
#>     q ranging from 2 to 5 
#> ===========================================================================
#> * Select a model: best_model(), pick_model()
#> * Accessors: n_clusters(), n_edges(), criteria(), clustering()
#> * Methods: summary(), plot(), logLik(), BIC(), nobs()
summary(fits)
#> A collection of diagonal normal-block-var models over q 
#> ===========================================================================
#>     q ranging from 2 to 5 
#> ===========================================================================
#>  nb_param q n_edges sparsity   loglik deviance      BIC      ICL     EBIC niter
#>        44 2       1        0 -631.232 1262.464 1433.677 1433.677 1435.063    10
#>        48 3       3        0 -486.925  973.851 1159.795 1159.795 1166.387     7
#>        53 4       6        0 -474.422  948.844 1153.432 1153.434 1170.067    13
#>        59 5      10        0 -470.235  940.470 1167.614 1167.614 1199.803    15
logLik(fits)
#> [1] -631.2322 -486.9254 -474.4218 -470.2349
BIC(fits)
#> [1] 1433.677 1159.795 1153.432 1167.614
plot(fits)

plot(fits, criteria = c("BIC", "ICL"))
```
